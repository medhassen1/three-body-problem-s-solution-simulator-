"""Differential correction of candidate (relative) periodic orbits and their certification.

A candidate is a tuple (vx, vy, T, perm, theta) meaning

    phi_T(s0(vx, vy)) = R(theta) P s0(vx, vy)

i.e. the orbit closes after time T up to a relabelling P of equal masses and a global
rotation R(theta).  The 12 residual equations are solved for the 4 unknowns
(vx, vy, T, theta) by Levenberg-Marquardt using the exact Jacobian from the variational
equations; the system is overdetermined but consistent because of the time-reversal
symmetry of the family.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import null_space
from scipy.optimize import least_squares

from . import kernels as K
from . import systems as S

_M = S.masses()
_I12 = np.eye(12).ravel()
_DV = S.sd_state(1.0, 0.0) - S.sd_state(0.0, 0.0)  # d s0 / d vx
_DW = S.sd_state(0.0, 1.0) - S.sd_state(0.0, 0.0)  # d s0 / d vy


def flow_stm(y0: np.ndarray, T: float, rtol: float = 1e-13, atol: float = 1e-15,
             maxsteps: int = 300_000):
    """Return (y(T), Phi(T)) with Phi the 12x12 state-transition matrix."""
    aug = np.concatenate([y0, _I12])
    out, steps, _, ok = K.integrate(aug, _M, 3, T, rtol, atol, 0.05, maxsteps)
    if not ok:
        raise RuntimeError("integration exceeded step budget (close encounter?)")
    return out[:12], out[12:].reshape(12, 12)


def _G(perm, theta) -> np.ndarray:
    """12x12 matrix of the symmetry y -> R(theta) P y."""
    P = np.zeros((3, 3))
    for i, j in enumerate(perm):
        P[i, j] = 1.0
    blk = np.kron(P, S.rotation(theta))
    G = np.zeros((12, 12))
    G[:6, :6] = blk
    G[6:, 6:] = blk
    return G


def _dG_dtheta(perm, theta) -> np.ndarray:
    P = np.zeros((3, 3))
    for i, j in enumerate(perm):
        P[i, j] = 1.0
    c, s = np.cos(theta), np.sin(theta)
    dR = np.array([[-s, -c], [c, -s]])
    blk = np.kron(P, dR)
    G = np.zeros((12, 12))
    G[:6, :6] = blk
    G[6:, 6:] = blk
    return G


@dataclass
class RefineResult:
    vx: float
    vy: float
    T: float
    perm: tuple
    theta: float
    residual: float
    converged: bool
    nfev: int
    energy: float = 0.0
    scaled_period: float = 0.0

    def state(self) -> np.ndarray:
        return S.sd_state(self.vx, self.vy)


def refine(vx, vy, T, perm, theta, rtol: float = 1e-13) -> RefineResult:
    perm = tuple(int(p) for p in perm)
    cache: dict = {}

    def evaluate(u):
        key = tuple(u)
        if cache.get("key") != key:
            s0 = S.sd_state(u[0], u[1])
            yT, Phi = flow_stm(s0, u[2], rtol)
            cache.update(key=key, s0=s0, yT=yT, Phi=Phi)
        return cache

    def fun(u):
        c = evaluate(u)
        return c["yT"] - _G(perm, u[3]) @ c["s0"]

    def jac(u):
        c = evaluate(u)
        G = _G(perm, u[3])
        Jm = np.empty((12, 4))
        Jm[:, 0] = c["Phi"] @ _DV - G @ _DV
        Jm[:, 1] = c["Phi"] @ _DW - G @ _DW
        f = np.empty(12)
        K.rhs(np.ascontiguousarray(c["yT"]), _M, 3, f)
        Jm[:, 2] = f
        Jm[:, 3] = -_dG_dtheta(perm, u[3]) @ c["s0"]
        return Jm

    sol = least_squares(
        fun, [vx, vy, T, theta], jac=jac, method="lm", xtol=1e-15, ftol=1e-15, gtol=1e-15,
        max_nfev=40,
    )
    res = float(np.linalg.norm(sol.fun))
    s0 = S.sd_state(sol.x[0], sol.x[1])
    E = S.total_energy(s0)
    return RefineResult(
        vx=float(sol.x[0]), vy=float(sol.x[1]), T=float(sol.x[2]), perm=perm,
        theta=float(sol.x[3]), residual=res, converged=res < 1e-9, nfev=int(sol.nfev),
        energy=E, scaled_period=S.scaled_period(sol.x[2], E),
    )


# ----------------------------------------------------------------------------------
# Certification
# ----------------------------------------------------------------------------------
def _reduced_basis() -> np.ndarray:
    """Orthonormal basis (12x8) of the subspace {sum m dr = 0, sum m dv = 0}."""
    C = np.zeros((4, 12))
    for i in range(3):
        C[0, 2 * i] = C[1, 2 * i + 1] = 1.0
        C[2, 6 + 2 * i] = C[3, 6 + 2 * i + 1] = 1.0
    return null_space(C)


_B = _reduced_basis()
_J12 = np.block([[np.zeros((6, 6)), np.eye(6)], [-np.eye(6), np.zeros((6, 6))]])


def _grad_E(y):
    r = y[:6].reshape(3, 2)
    v = y[6:12].reshape(3, 2)
    g = np.zeros(12)
    for i in range(3):
        for j in range(3):
            if i != j:
                d = r[i] - r[j]
                g[2 * i : 2 * i + 2] += d / np.linalg.norm(d) ** 3
    g[6:] = v.ravel()
    return g


def _grad_L(y):
    r = y[:6].reshape(3, 2)
    v = y[6:12].reshape(3, 2)
    g = np.zeros(12)
    g[0:6:2], g[1:6:2] = v[:, 1], -v[:, 0]          # dL/dx = vy, dL/dy = -vx
    g[6:12:2], g[7:12:2] = -r[:, 1], r[:, 0]        # dL/dvx = -y, dL/dvy = x
    return g


def _rot_generator(y):
    r = y[:6].reshape(3, 2)
    v = y[6:12].reshape(3, 2)
    return np.concatenate([np.c_[-r[:, 1], r[:, 0]].ravel(), np.c_[-v[:, 1], v[:, 0]].ravel()])


def nontrivial_multipliers(Jret: np.ndarray, s0: np.ndarray):
    """Exact deflation of the trivial multipliers of a return map.

    Within the CoM/momentum-free subspace (8-d) restrict to ker(dE, dL) and quotient out the
    flow vector and the rotation generator, which are exact eigenvectors with eigenvalue 1.
    The quotient is 4-d and carries only the nontrivial multipliers (no Jordan blocks).
    Returns (multipliers, invariance_defect) where the defect measures how far the
    assumed invariant subspace is from invariant (should be ~0).
    """
    B = _B
    f = np.empty(12)
    K.rhs(np.ascontiguousarray(s0), _M, 3, f)
    constraints = np.stack([B.T @ _grad_E(s0), B.T @ _grad_L(s0)])
    W = null_space(constraints)                    # 8x6 : ker dE & dL in reduced coords
    X = np.stack([B.T @ f, B.T @ _rot_generator(s0)], axis=1)
    Xw = W.T @ X                                   # express in W coordinates
    U, _ = np.linalg.qr(Xw)
    C = null_space(U.T)                            # 6x4 complement
    Jred = B.T @ Jret @ B
    JW = W.T @ Jred @ W
    defect = float(np.linalg.norm(JW @ U - U))     # span{flow, rotation} must be fixed by J
    return np.linalg.eigvals(C.T @ JW @ C), defect


def cycle_order(perm, theta, kmax: int = 12) -> int | None:
    """Smallest k with G^k = I (the relabelling+rotation is undone after k returns), else None."""
    G = _G(perm, theta)
    M = np.eye(12)
    for k in range(1, kmax + 1):
        M = G @ M
        if np.linalg.norm(M - np.eye(12)) < 1e-6:
            return k
    return None


@dataclass
class Certificate:
    closure_dopri5: float
    closure_dop853: float
    closure_loose: float
    energy_drift: float
    symplectic_defect: float
    multipliers: np.ndarray = field(default_factory=lambda: np.zeros(4, complex))  # of one return
    reciprocity_defect: float = 0.0
    amplification: float = 1.0       # ||Phi(T)||_2: how much the orbit amplifies integration error
    invariance_defect: float = 0.0   # how far span{flow, rotation} is from fixed by the return map
    n_cycle: int = 1                 # returns needed to undo the relabelling/rotation (0 = never)
    closure_fine: float = 0.0        # closure at rtol 1e-14 (DOPRI5)
    conv_ratio: float = 1.0          # closure(rtol 1e-12) / closure(rtol 1e-14): >>1 for a real orbit
    persist_n: int = 1               # number of periods used in the persistence check
    persist_err: float = 0.0         # |y(nT) - G^n y0| / amplification of n periods

    # Thresholds are expressed relative to the error amplification ||Phi||, because a
    # sensitive orbit legitimately closes less tightly in absolute terms.  Constants are
    # ~10-100x the tolerance of the integrator used for each check.
    CLOSURE_TIGHT = 1e-11   # DOPRI5, rtol 1e-13
    CLOSURE_INDEP = 1e-10   # SciPy DOP853, rtol 1e-13
    CLOSURE_LOOSE = 1e-7    # DOPRI5, rtol 1e-9
    SYMPLECTIC = 1e-9       # relative to ||Phi||^2
    ENERGY = 1e-9           # DOPRI5 is not symplectic: error grows ~linearly in step count
    PERSIST = 1e-10         # relative to amplification over n periods
    INVARIANCE = 1e-7       # relative to amplification; larger means the deflation is not trustworthy
    STABLE_TOL = 1e-7       # |lambda|-1 tolerance relative to amplification

    @property
    def full_multipliers(self) -> np.ndarray:
        """Multipliers of the full cycle (identity relabelling): lambda^n_cycle."""
        return self.multipliers ** max(self.n_cycle, 1)

    @property
    def max_multiplier(self) -> float:
        return float(np.max(np.abs(self.full_multipliers)))

    @property
    def passed(self) -> bool:
        a = self.amplification
        return (
            self.closure_dopri5 < self.CLOSURE_TIGHT * a
            and self.closure_dop853 < self.CLOSURE_INDEP * a
            and self.closure_loose < self.CLOSURE_LOOSE * a
            and self.energy_drift < self.ENERGY
            and self.symplectic_defect < self.SYMPLECTIC * a * a
            and self.persist_err < self.PERSIST
        )

    @property
    def tier(self) -> str:
        """'certified': every check passes.  'conditional': the orbit is real - its closure error
        converges to zero as the tolerance tightens - but encounter-driven error amplification
        keeps it above the certified floor.  'rejected': neither."""
        if self.passed:
            return "certified"
        if (self.conv_ratio > 10.0 and self.closure_fine < 1e-8 * self.amplification
                and self.closure_dop853 < 1e-7 * self.amplification
                and self.invariance_defect < 10 * self.INVARIANCE * self.amplification):
            return "conditional"
        return "rejected"

    @property
    def stability(self) -> str:
        """'stable' (all nontrivial multipliers on the unit circle), 'unstable', or 'indeterminate'."""
        if self.invariance_defect > self.INVARIANCE * self.amplification:
            return "indeterminate"
        tol = self.STABLE_TOL * self.amplification
        return "stable" if self.max_multiplier < 1.0 + tol else "unstable"

    @property
    def linearly_stable(self) -> bool:
        return self.stability == "stable"


def _ode_rhs(_t, y):
    out = np.empty_like(y)
    K.rhs(y, _M, 3, out)
    return out


def certify(r: RefineResult) -> Certificate:
    """Independent checks of a refined orbit.

    1. closure with our DOPRI5 at rtol 1e-13;
    2. closure with SciPy's DOP853 (independent implementation, different order);
    3. closure at a loose tolerance (rtol 1e-9) - the orbit must not be an artifact of
       over-tight tolerances;
    4. energy conservation along the orbit; symplecticity of the monodromy matrix;
    5. persistence over several periods (a near-miss closes once but drifts away);
    6. nontrivial Floquet multipliers of the return map and their reciprocity.
    """
    s0 = r.state()
    G = _G(r.perm, r.theta)
    target = G @ s0
    yT, Phi = flow_stm(s0, r.T, 1e-13)
    c1 = float(np.linalg.norm(yT - target))

    sol = solve_ivp(_ode_rhs, (0, r.T), s0, method="DOP853", rtol=1e-13, atol=1e-15)
    c2 = float(np.linalg.norm(sol.y[:, -1] - target))

    yl, _, _, _ = K.integrate(s0, _M, 3, r.T, 1e-9, 1e-12, 0.05, 2_000_000)
    c3 = float(np.linalg.norm(yl - target))

    ya, _, _, _ = K.integrate(s0, _M, 3, r.T, 1e-12, 1e-14, 0.05, 5_000_000)
    yb, _, _, _ = K.integrate(s0, _M, 3, r.T, 1e-14, 1e-16, 0.05, 20_000_000)
    ca, cb = float(np.linalg.norm(ya - target)), float(np.linalg.norm(yb - target))

    E0 = S.total_energy(s0)
    drift = abs(S.total_energy(yT) - E0) / abs(E0)
    sym = float(np.linalg.norm(Phi.T @ _J12 @ Phi - _J12))

    Jret = np.linalg.solve(G, Phi)
    nontriv, inv_defect = nontrivial_multipliers(Jret, s0)
    recip = max(np.min(np.abs(nontriv - 1.0 / l)) for l in nontriv)

    # persistence: grow n while the accumulated amplification stays moderate
    n = 1
    Mn = Jret.copy()
    while n < 10 and np.linalg.norm(Mn @ Jret, 2) < 1e4:
        Mn = Mn @ Jret
        n += 1
    amp_n = float(max(1.0, np.linalg.norm(Mn, 2)))
    if n > 1:
        yn, _, _, ok = K.integrate(s0, _M, 3, n * r.T, 1e-13, 1e-15, 0.05, 3_000_000)
        Gn = np.linalg.matrix_power(G, n)
        pers = float(np.linalg.norm(yn - Gn @ s0)) / amp_n if ok else np.inf
    else:
        pers = c1 / amp_n
    k = cycle_order(r.perm, r.theta)
    return Certificate(
        closure_dopri5=c1, closure_dop853=c2, closure_loose=c3, energy_drift=drift,
        symplectic_defect=sym, multipliers=nontriv, reciprocity_defect=float(recip),
        amplification=float(max(1.0, np.linalg.norm(Phi, 2))), invariance_defect=inv_defect,
        n_cycle=k or 1, persist_n=n, persist_err=pers, closure_fine=cb,
        conv_ratio=ca / max(cb, 1e-16),
    )
