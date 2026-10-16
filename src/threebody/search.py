"""Massively parallel search for periodic orbits in the Suvakov-Dmitrasinovic family.

Pipeline:  grid scan -> local minima of the recurrence mismatch -> Newton refinement ->
primitive-period reduction -> certification -> de-duplication by (scaled period, energy).
"""
from __future__ import annotations

import json
import time
from dataclasses import asdict, dataclass

import numpy as np

from . import kernels as K
from . import refine as R
from . import systems as S

COLS = ("D", "t_best", "perm", "theta", "n_events", "status", "min_r", "steps",
        "t_first", "perm_first", "theta_first")
VMAX_BOUND = np.sqrt(2.5 / 3.0)  # E = 3|v|^2 - 5/2 < 0


@dataclass
class ScanConfig:
    n: int = 400              # grid is n x n over (0, vmax]^2
    vmax: float = 1.0
    tmax: float = 30.0
    rtol: float = 1e-9
    rmin: float = 1e-3        # pair distance treated as a collision
    rmax: float = 50.0        # pair distance treated as ejection
    hmax: float = 0.1
    maxsteps: int = 2_000_000
    dthr: float = 1e-1


def grid_points(cfg: ScanConfig):
    ax = (np.arange(cfg.n) + 0.5) * cfg.vmax / cfg.n
    VX, VY = np.meshgrid(ax, ax, indexing="ij")
    return ax, VX, VY


def scan(cfg: ScanConfig, progress=True, chunk: int = 20_000):
    """Return dict with the (n, n) mismatch map and all per-point scan columns."""
    ax, VX, VY = grid_points(cfg)
    vx, vy = VX.ravel().copy(), VY.ravel().copy()
    out = np.empty((vx.size, len(COLS)))
    t0 = time.time()
    for a in range(0, vx.size, chunk):
        b = min(a + chunk, vx.size)
        out[a:b] = K.scan_grid(vx[a:b], vy[a:b], cfg.tmax, cfg.rtol, cfg.rmin, cfg.rmax,
                               cfg.hmax, cfg.maxsteps, cfg.dthr)
        if progress:
            el = time.time() - t0
            print(f"  scan {b}/{vx.size}  {b / el:,.0f} traj/s", flush=True)
    return {"axis": ax, "cols": out.reshape(cfg.n, cfg.n, len(COLS)), "wall": time.time() - t0}


def local_minima(Dmap: np.ndarray, thresh: float):
    """Indices of strict local minima (8-neighbourhood) with D < thresh."""
    n0, n1 = Dmap.shape
    P = np.pad(Dmap, 1, constant_values=np.inf)
    centre = P[1:-1, 1:-1]
    is_min = centre < thresh
    for da in (-1, 0, 1):
        for db in (-1, 0, 1):
            if da == 0 and db == 0:
                continue
            is_min &= centre < P[1 + da : 1 + da + n0, 1 + db : 1 + db + n1]
    return np.argwhere(is_min)


def candidates(scan_out: dict, thresh: float = 0.2):
    cols = scan_out["cols"]
    D = cols[..., 0].copy()
    D[cols[..., 5] != K.OK] = np.inf   # ignore collided / escaped / step-starved runs
    ax = scan_out["axis"]
    out = []
    for i, j in local_minima(D, thresh):
        c = cols[i, j]
        out.append(dict(vx=float(ax[i]), vy=float(ax[j]), D=float(c[0]), T=float(c[1]),
                        perm=int(c[2]), theta=float(c[3])))
    out.sort(key=lambda d: d["D"])
    return out


def primitive_reduce(r: R.RefineResult, tmax_factor: float = 1.001, max_iter: int = 6):
    """Replace a multiple of the period by the earliest acceptable return of the refined orbit."""
    res = np.empty(11)
    cur = r
    for _ in range(max_iter):
        K.scan_one(cur.vx, cur.vy, cur.T * tmax_factor, 1e-12, 1e-4, 1e3, 0.05, 2_000_000,
                   1e-5, res)
        tf = res[8]
        if np.isnan(tf) or tf > 0.98 * cur.T:
            return cur
        perm = tuple(int(x) for x in K.PERMS[int(res[9])])
        nxt = R.refine(cur.vx, cur.vy, tf, perm, res[10])
        if not nxt.converged:
            return cur
        cur = nxt
    return cur


@dataclass
class Orbit:
    """A certified (relative) periodic orbit, stored canonically for the FULL cycle."""
    vx: float
    vy: float
    T_return: float           # time to the first return up to relabelling/rotation
    perm: tuple
    theta: float
    n_cycle: int              # returns until the relabelling is undone
    T: float                  # full period = n_cycle * T_return
    energy: float
    scaled_period: float      # T |E|^(3/2), scale-invariant
    residual: float
    passed: bool
    stability: str            # stable / unstable / indeterminate
    max_multiplier: float     # max |lambda| of the nontrivial full-cycle multipliers
    multipliers: list         # full-cycle nontrivial multipliers as [re, im]
    amplification: float
    invariance_defect: float
    persist_n: int
    tier: str                 # certified / conditional (see Certificate.tier)
    min_r: float              # closest pair approach along the orbit
    grid_D: float

    @property
    def linearly_stable(self) -> bool:
        return self.stability == "stable"

    @property
    def lyapunov_per_period(self) -> float:
        """ln(max|lambda|): exponential instability rate per full period (0 if stable)."""
        return float(np.log(max(self.max_multiplier, 1.0)))


def _min_r(r: R.RefineResult) -> float:
    res = np.empty(11)
    K.scan_one(r.vx, r.vy, r.T, 1e-10, 1e-6, 1e3, 0.05, 5_000_000, 0.0, res)
    return float(res[6])


def process_candidate(c: dict) -> Orbit | None:
    try:
        perm = tuple(int(x) for x in K.PERMS[c["perm"]])
        r = R.refine(c["vx"], c["vy"], c["T"], perm, c["theta"])
        if not r.converged:
            return None
        r = primitive_reduce(r)
        cert = R.certify(r)
        if cert.tier == "rejected":
            return None
    except Exception:
        return None
    k = cert.n_cycle
    T_full = r.T * k
    return Orbit(
        vx=r.vx, vy=r.vy, T_return=r.T, perm=r.perm, theta=r.theta, n_cycle=k, T=T_full,
        energy=r.energy, scaled_period=S.scaled_period(T_full, r.energy), residual=r.residual,
        passed=bool(cert.passed), stability=cert.stability, max_multiplier=cert.max_multiplier,
        multipliers=[[float(z.real), float(z.imag)] for z in cert.full_multipliers],
        amplification=cert.amplification, invariance_defect=cert.invariance_defect,
        persist_n=cert.persist_n, tier=cert.tier, min_r=_min_r(r), grid_D=c["D"],
    )


def reflect(vx: float, vy: float):
    """Orbits come in symmetry classes: (vx,vy) ~ (vx,-vy) ~ (-vx,vy) ~ (-vx,-vy)."""
    return [(vx, vy), (vx, -vy), (-vx, vy), (-vx, -vy)]


def dedupe(orbits: list[Orbit], rel_T: float = 2e-4, rel_lam: float = 1e-2) -> list[Orbit]:
    """Merge orbits with the same scaled period and Floquet spectrum.

    The fingerprint is invariant under rescaling, reflection, relabelling and the choice of
    starting syzygy, so rescaled copies of one orbit (the same figure-8 entered from two
    different collinear configurations) collapse to one representative (smallest residual).
    """
    good = sorted((o for o in orbits if o.tier != "rejected"), key=lambda o: o.scaled_period)
    groups: list[list[Orbit]] = []
    for o in good:
        for g in groups:
            ref = g[0]
            if (abs(o.scaled_period - ref.scaled_period) <= rel_T * ref.scaled_period
                    and abs(o.max_multiplier - ref.max_multiplier)
                    <= rel_lam * max(1.0, ref.max_multiplier)):
                g.append(o)
                break
        else:
            groups.append([o])
    return [min(g, key=lambda o: (o.tier != "certified", o.residual)) for g in groups]


def run_pipeline(cfg: ScanConfig, thresh: float = 0.2, workers: int | None = None,
                 max_candidates: int | None = None, progress=True):
    """Scan -> candidates -> parallel refinement. Returns (scan_out, candidates, orbits)."""
    import concurrent.futures as cf
    import multiprocessing as mp
    import os

    out = scan(cfg, progress=progress)
    cands = candidates(out, thresh)
    if max_candidates:
        cands = cands[:max_candidates]
    workers = workers or os.cpu_count() or 1
    t0 = time.time()
    orbits: list[Orbit] = []
    with cf.ProcessPoolExecutor(workers, mp_context=mp.get_context("spawn")) as ex:
        for i, o in enumerate(ex.map(process_candidate, cands, chunksize=4)):
            if o is not None:
                orbits.append(o)
            if progress and (i + 1) % 100 == 0:
                print(f"  refined {i + 1}/{len(cands)}  ({time.time() - t0:.0f}s)", flush=True)
    return out, cands, orbits


def save_orbits(orbits: list[Orbit], path: str):
    with open(path, "w") as f:
        json.dump([asdict(o) for o in orbits], f, indent=1)


def load_orbits(path: str) -> list[Orbit]:
    with open(path) as f:
        return [Orbit(**{**d, "perm": tuple(d["perm"])}) for d in json.load(f)]
