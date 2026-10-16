"""Robustness of periodic three-body orbits to a fourth, lighter body.

Protocol (fixed so results are comparable between orbits and runs)
------------------------------------------------------------------
* The 3-body orbit has masses 1, period ``T`` and extreme pair separations
  ``[r_min, r_max]`` measured on the unperturbed orbit.
* A fourth body of mass ``mu`` is placed at radius ``rho`` and polar angle ``phi`` from the
  3-body barycentre, moving at the circular speed about the total interior mass in direction
  ``sign = +-1``.  The 4-body system is then moved to its own barycentric frame.
* The orbit is *disrupted* the first time any pair among the original three exceeds
  ``cut * r_max`` (a body has left the configuration), or two of them come within ``rcoll``.
* Survival time ``tau`` is the disruption time, right-censored at ``n_periods * T``.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numba import njit, prange

from . import kernels as K

SURVIVED, DISRUPTED, COLLIDED, STARVED = 0, 1, 2, 3


@njit(cache=True)
def _disrupt_time(y0, m, tmax, rtol, rcut, rcoll, maxsteps):
    """Integrate the 4-body system; return (time, status)."""
    n = 4
    nv = 16
    y = y0.copy()
    k = np.empty((7, nv))
    ynew = np.empty(nv)
    err = np.empty(nv)
    K.rhs(y, m, n, k[0])
    t = 0.0
    h = 1e-3
    steps = 0
    while t < tmax:
        if steps >= maxsteps:
            return t, STARVED
        if t + h > tmax:
            h = tmax - t
        if h > 0.1:
            h = 0.1
        K._dopri5_step(y, h, m, n, k, ynew, err)
        en = K._err_norm(y, ynew, err, rtol, 1e-12)
        if en <= 1.0:
            t += h
            for i in range(nv):
                y[i] = ynew[i]
                k[0, i] = k[6, i]
            steps += 1
            for i in range(3):
                for j in range(i + 1, 3):
                    dx = y[2 * j] - y[2 * i]
                    dy = y[2 * j + 1] - y[2 * i + 1]
                    r = np.sqrt(dx * dx + dy * dy)
                    if r > rcut:
                        return t, DISRUPTED
                    if r < rcoll:
                        return t, COLLIDED
        fac = 0.9 * en ** (-0.2) if en > 0 else 5.0
        h *= min(5.0, max(0.2, fac))
    return t, SURVIVED


@njit(parallel=True, cache=True)
def _batch(Y0, M, tmax, rtol, rcut, rcoll, maxsteps):
    ntr = Y0.shape[0]
    out = np.empty((ntr, 2))
    for i in prange(ntr):
        t, st = _disrupt_time(Y0[i], M[i], tmax, rtol, rcut, rcoll, maxsteps)
        out[i, 0] = t
        out[i, 1] = st
    return out


def pair_range(s0: np.ndarray, T: float):
    """(r_min, r_max) over the unperturbed orbit."""
    res = np.empty(11)
    K.scan_one(s0[6], s0[7], T, 1e-11, 1e-9, 1e3, 0.02, 5_000_000, 0.0, res)
    m = np.ones(3)
    y, _, _, _ = K.integrate(s0, m, 3, 0.0, 1e-12, 1e-14, 0.05, 10)
    # sample r_max densely (scan_one only tracks r_min)
    rmax = 0.0
    t_grid = np.linspace(0, T, 2000)
    cur, tprev = s0.copy(), 0.0
    for t in t_grid[1:]:
        cur, _, _, _ = K.integrate(cur, m, 3, t - tprev, 1e-11, 1e-13, 0.05, 1_000_000)
        tprev = t
        r = cur[:6].reshape(3, 2)
        for i, j in ((0, 1), (0, 2), (1, 2)):
            rmax = max(rmax, np.linalg.norm(r[i] - r[j]))
    return float(res[6]), float(rmax)


def build_state(s0: np.ndarray, mu: float, rho: float, phi: float, sign: int):
    """4-body state in the barycentric frame; returns (y0, masses)."""
    M3 = 3.0
    v_c = np.sqrt((M3 + mu) / rho)
    pos4 = rho * np.array([np.cos(phi), np.sin(phi)])
    vel4 = sign * v_c * np.array([-np.sin(phi), np.cos(phi)])
    m = np.array([1.0, 1.0, 1.0, mu])
    r = np.vstack([s0[:6].reshape(3, 2), pos4])
    v = np.vstack([s0[6:12].reshape(3, 2), vel4])
    r -= (m[:, None] * r).sum(0) / m.sum()
    v -= (m[:, None] * v).sum(0) / m.sum()
    return np.concatenate([r.ravel(), v.ravel()]), m


@dataclass
class Protocol:
    n_periods: int = 100
    rhos: tuple = (3.0, 5.0)
    n_phi: int = 6
    signs: tuple = (1, -1)
    cut: float = 3.0
    rcoll: float = 1e-5
    rtol: float = 1e-10
    maxsteps: int = 5_000_000


def survival(s0: np.ndarray, T: float, rmax: float, mus, proto: Protocol = Protocol()):
    """Disruption times for every (mu, rho, phi, sign) trial.

    Returns a structured dict of arrays with one row per trial.
    """
    Y, Ms, meta = [], [], []
    phis = np.linspace(0, 2 * np.pi, proto.n_phi, endpoint=False)
    for mu in mus:
        for rho in proto.rhos:
            for phi in phis:
                for sg in proto.signs:
                    y, m = build_state(s0, mu, rho, phi, sg)
                    Y.append(y)
                    Ms.append(m)
                    meta.append((mu, rho, phi, sg))
    out = _batch(np.array(Y), np.array(Ms), proto.n_periods * T, proto.rtol,
                 proto.cut * rmax, proto.rcoll, proto.maxsteps)
    meta = np.array(meta)
    return dict(mu=meta[:, 0], rho=meta[:, 1], phi=meta[:, 2], sign=meta[:, 3],
                tau=out[:, 0], status=out[:, 1].astype(int), horizon=proto.n_periods * T)


def survival_probability(res: dict, mus):
    """P(orbit survives the horizon) for each mu, over placements."""
    p = []
    for mu in mus:
        sel = res["mu"] == mu
        p.append(float(np.mean(res["status"][sel] == SURVIVED)))
    return np.array(p)


def median_log_tau(res: dict, mu: float, T: float):
    """Median disruption time in periods (censored at the horizon)."""
    sel = res["mu"] == mu
    return float(np.median(res["tau"][sel]) / T)
