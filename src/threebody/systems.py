"""Initial conditions, presets and conserved quantities."""
from __future__ import annotations

import numpy as np

from . import kernels as K

# (vx, vy) of the Suvakov-Dmitrasinovic family: x = (-1, 1, 0), v = (v, v, -2v), m = 1.
# Values are the presets from the original JS simulator (medhassen1/three-body-problem-s-solution-simulator-).
PRESETS: dict[str, tuple[float, float]] = {
    "figure8": (0.347111, 0.532728),
    "butterfly1": (0.306893, 0.125507),
    "butterfly2": (0.392955, 0.097579),
    "bumblebee": (0.184279, 0.587188),
    "dragonfly": (0.080584, 0.588836),
    "goggles": (0.083300, 0.127889),
    "moth1": (0.464445, 0.396060),
    "moth2": (0.439166, 0.452968),
}


def sd_state(vx: float, vy: float) -> np.ndarray:
    """12-vector [x0,y0,x1,y1,x2,y2, vx0,vy0,...] for the SD family."""
    return np.array([-1, 0, 1, 0, 0, 0, vx, vy, vx, vy, -2 * vx, -2 * vy], dtype=float)


def masses(n: int = 3) -> np.ndarray:
    return np.ones(n)


def total_energy(y: np.ndarray, m: np.ndarray | None = None) -> float:
    n = len(y) // 4 if m is None else len(m)
    m = np.ones(n) if m is None else m
    return float(K.energy(np.ascontiguousarray(y[: 4 * n]), m, n))


def angular_momentum(y: np.ndarray, m: np.ndarray | None = None) -> float:
    n = len(y) // 4 if m is None else len(m)
    m = np.ones(n) if m is None else m
    r = y[: 2 * n].reshape(n, 2)
    v = y[2 * n : 4 * n].reshape(n, 2)
    return float(np.sum(m * (r[:, 0] * v[:, 1] - r[:, 1] * v[:, 0])))


def scaled_period(T: float, E: float) -> float:
    """Scale-invariant period T*|E|^(3/2) (Kepler scaling, G = m = 1)."""
    return float(T * abs(E) ** 1.5)


def rotation(theta: float) -> np.ndarray:
    c, s = np.cos(theta), np.sin(theta)
    return np.array([[c, -s], [s, c]])


def relabel_rotate(y: np.ndarray, perm, theta: float) -> np.ndarray:
    """Apply R(theta) P to a 3-body state: body i of the result is body perm[i] of y, rotated."""
    r = y[:6].reshape(3, 2)[list(perm)] @ rotation(theta).T
    v = y[6:12].reshape(3, 2)[list(perm)] @ rotation(theta).T
    return np.concatenate([r.ravel(), v.ravel()])
