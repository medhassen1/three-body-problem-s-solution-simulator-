"""Benchmarks: integrator work-precision and parallel scaling of the orbit scan."""
from __future__ import annotations

import time

import numpy as np
from scipy.integrate import solve_ivp

from . import kernels as K
from . import refine as R
from . import systems as S

_M = S.masses()
FIXED = {0: "RK4", 1: "Velocity Verlet", 2: "Yoshida-4"}


def _time(fn, repeat=3):
    best = np.inf
    out = None
    for _ in range(repeat):
        t = time.perf_counter()
        out = fn()
        best = min(best, time.perf_counter() - t)
    return best, out


def _rhs_py(_t, y):
    o = np.empty_like(y)
    K.rhs(y, _M, 3, o)
    return o


def work_precision(orbit: str = "figure8", T0: float = 6.32589, n_periods: int = 10,
                   fixed_steps=(200, 400, 800, 1600, 3200, 6400, 12800, 25600, 51200),
                   rtols=(1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10, 1e-11, 1e-12, 1e-13)):
    """Final-state error vs wall time for each integrator over ``n_periods`` periods.

    The reference solution is DOPRI5 at rtol 1e-14; it is cross-checked against SciPy's
    DOP853 at the same tolerance and the disagreement is reported so the reference error is
    visible instead of assumed.
    """
    r = R.refine(*S.PRESETS[orbit], T0, (0, 1, 2), 0.0)
    y0, Tend = r.state(), n_periods * r.T
    ref, _, _, _ = K.integrate(y0, _M, 3, Tend, 1e-14, 1e-16, 0.05, 50_000_000)
    alt = solve_ivp(_rhs_py, (0, Tend), y0, method="DOP853", rtol=1e-14, atol=1e-16).y[:, -1]
    E0 = S.total_energy(y0)
    rows = []

    def add(method, param, wall, y, nfe):
        rows.append(dict(method=method, param=param, wall=wall, nfev=nfe,
                         err=float(np.linalg.norm(y - ref)),
                         dE=abs(S.total_energy(y) - E0) / abs(E0)))

    K.fixed_integrate(y0, _M, 3, 1.0, 10, 0)  # warm-up / JIT
    K.integrate(y0, _M, 3, 1.0, 1e-6, 1e-9, 0.1, 1000)
    for m, name in FIXED.items():
        for n in fixed_steps:
            wall, (y, nf) = _time(lambda: K.fixed_integrate(y0, _M, 3, Tend, n, m))
            add(name, n, wall, y, nf)
    for rt in rtols:
        wall, (y, steps, nfev, ok) = _time(lambda: K.integrate(y0, _M, 3, Tend, rt, rt * 1e-2, 0.1, 50_000_000))
        if ok:
            add("DOPRI5 (numba)", rt, wall, y, nfev)
    for rt in rtols:
        def go():
            sol = solve_ivp(_rhs_py, (0, Tend), y0, method="DOP853", rtol=rt, atol=rt * 1e-2)
            return sol
        wall, sol = _time(go, repeat=1)
        add("DOP853 (SciPy)", rt, wall, sol.y[:, -1], int(sol.nfev))
    return dict(orbit=orbit, n_periods=n_periods, reference_disagreement=float(np.linalg.norm(alt - ref)),
                rows=rows)


def scaling(n: int = 120, tmax: float = 30.0, threads=(1, 2, 4, 6, 8, 10)):
    """Throughput (trajectories/s) of the grid scan against the number of threads."""
    import numba

    from .search import ScanConfig, grid_points

    cfg = ScanConfig(n=n, tmax=tmax)
    _, VX, VY = grid_points(cfg)
    vx, vy = VX.ravel().copy(), VY.ravel().copy()
    K.scan_grid(vx[:64], vy[:64], 5.0, cfg.rtol, cfg.rmin, cfg.rmax, cfg.hmax, cfg.maxsteps, cfg.dthr)
    maxt = numba.config.NUMBA_NUM_THREADS
    rows = []
    for k in threads:
        if k > maxt:
            continue
        numba.set_num_threads(k)
        t = time.perf_counter()
        out = K.scan_grid(vx, vy, cfg.tmax, cfg.rtol, cfg.rmin, cfg.rmax, cfg.hmax, cfg.maxsteps, cfg.dthr)
        wall = time.perf_counter() - t
        rows.append(dict(threads=k, wall=wall, rate=vx.size / wall, checksum=float(np.nansum(out[:, 0]))))
    numba.set_num_threads(maxt)
    base = rows[0]["rate"]
    for r_ in rows:
        r_["speedup"] = r_["rate"] / base
    return rows
