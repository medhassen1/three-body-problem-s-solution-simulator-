"""Numba kernels: N-body right-hand side, adaptive DOPRI5, fixed-step integrators,
and the batched recurrence scan used by the orbit search.

State layout for n planar bodies: ``y = [x0,y0,x1,y1,... | vx0,vy0,vx1,vy1,...]`` (length 4n).
If ``len(y) > 4n`` the tail is a row-major (4n x 4n) state-transition matrix that is
advanced with the variational equations. G = 1 throughout.
"""
from __future__ import annotations

import numpy as np
from numba import njit, prange

# Permutations of three equal-mass bodies, used to match returns up to relabelling.
PERMS = np.array(
    [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]], dtype=np.int64
)

# Search status codes
OK, COLLISION, ESCAPE, MAXSTEPS = 0, 1, 2, 3


@njit(cache=True)
def rhs(y, m, n, out):
    """Gravitational RHS; also the variational equations when y carries an STM."""
    n2 = 2 * n
    n4 = 4 * n
    for i in range(n2):
        out[i] = y[n2 + i]
        out[n2 + i] = 0.0
    stm = y.shape[0] > n4
    K = np.zeros((n2, n2)) if stm else np.zeros((1, 1))
    for i in range(n):
        for j in range(i + 1, n):
            dx = y[2 * j] - y[2 * i]
            dy = y[2 * j + 1] - y[2 * i + 1]
            r2 = dx * dx + dy * dy
            r = np.sqrt(r2)
            inv3 = 1.0 / (r2 * r)
            out[n2 + 2 * i] += m[j] * dx * inv3
            out[n2 + 2 * i + 1] += m[j] * dy * inv3
            out[n2 + 2 * j] -= m[i] * dx * inv3
            out[n2 + 2 * j + 1] -= m[i] * dy * inv3
            if stm:
                inv5 = inv3 / r2
                hxx = inv3 - 3.0 * dx * dx * inv5
                hxy = -3.0 * dx * dy * inv5
                hyy = inv3 - 3.0 * dy * dy * inv5
                # d a_i / d r_j = m_j H ; d a_i / d r_i = -m_j H (and symmetric for j)
                for a in range(2):
                    for b in range(2):
                        h = hxx if (a == 0 and b == 0) else (hyy if (a == 1 and b == 1) else hxy)
                        K[2 * i + a, 2 * j + b] += m[j] * h
                        K[2 * j + a, 2 * i + b] += m[i] * h
                        K[2 * i + a, 2 * i + b] -= m[j] * h
                        K[2 * j + a, 2 * j + b] -= m[i] * h
    if stm:
        for r in range(n2):
            for c in range(n4):
                out[n4 + r * n4 + c] = y[n4 + (n2 + r) * n4 + c]
        for r in range(n2):
            for c in range(n4):
                s = 0.0
                for k in range(n2):
                    s += K[r, k] * y[n4 + k * n4 + c]
                out[n4 + (n2 + r) * n4 + c] = s


@njit(cache=True)
def energy(y, m, n):
    ke = 0.0
    pe = 0.0
    for i in range(n):
        ke += 0.5 * m[i] * (y[2 * n + 2 * i] ** 2 + y[2 * n + 2 * i + 1] ** 2)
        for j in range(i + 1, n):
            dx = y[2 * j] - y[2 * i]
            dy = y[2 * j + 1] - y[2 * i + 1]
            pe -= m[i] * m[j] / np.sqrt(dx * dx + dy * dy)
    return ke + pe


# ----------------------------------------------------------------------------------
# Adaptive Dormand-Prince 5(4)
# ----------------------------------------------------------------------------------
@njit(cache=True)
def _dopri5_step(y, h, m, n, k, ynew, err):
    """One DOPRI5 step. ``k[0]`` must hold f(y). Fills k[1..6], ynew, err; k[6] = f(ynew)."""
    nv = y.shape[0]
    tmp = np.empty(nv)
    for i in range(nv):
        tmp[i] = y[i] + h * (1.0 / 5.0) * k[0, i]
    rhs(tmp, m, n, k[1])
    for i in range(nv):
        tmp[i] = y[i] + h * (3.0 / 40.0 * k[0, i] + 9.0 / 40.0 * k[1, i])
    rhs(tmp, m, n, k[2])
    for i in range(nv):
        tmp[i] = y[i] + h * (44.0 / 45.0 * k[0, i] - 56.0 / 15.0 * k[1, i] + 32.0 / 9.0 * k[2, i])
    rhs(tmp, m, n, k[3])
    for i in range(nv):
        tmp[i] = y[i] + h * (
            19372.0 / 6561.0 * k[0, i] - 25360.0 / 2187.0 * k[1, i]
            + 64448.0 / 6561.0 * k[2, i] - 212.0 / 729.0 * k[3, i]
        )
    rhs(tmp, m, n, k[4])
    for i in range(nv):
        tmp[i] = y[i] + h * (
            9017.0 / 3168.0 * k[0, i] - 355.0 / 33.0 * k[1, i] + 46732.0 / 5247.0 * k[2, i]
            + 49.0 / 176.0 * k[3, i] - 5103.0 / 18656.0 * k[4, i]
        )
    rhs(tmp, m, n, k[5])
    for i in range(nv):
        ynew[i] = y[i] + h * (
            35.0 / 384.0 * k[0, i] + 500.0 / 1113.0 * k[2, i] + 125.0 / 192.0 * k[3, i]
            - 2187.0 / 6784.0 * k[4, i] + 11.0 / 84.0 * k[5, i]
        )
    rhs(ynew, m, n, k[6])
    for i in range(nv):
        err[i] = h * (
            71.0 / 57600.0 * k[0, i] - 71.0 / 16695.0 * k[2, i] + 71.0 / 1920.0 * k[3, i]
            - 17253.0 / 339200.0 * k[4, i] + 22.0 / 525.0 * k[5, i] - 1.0 / 40.0 * k[6, i]
        )


@njit(cache=True)
def _err_norm(y, ynew, err, rtol, atol):
    s = 0.0
    nv = y.shape[0]
    for i in range(nv):
        sc = atol + rtol * max(abs(y[i]), abs(ynew[i]))
        s += (err[i] / sc) ** 2
    return np.sqrt(s / nv)


@njit(cache=True)
def integrate(y0, m, n, t1, rtol, atol, hmax, maxsteps):
    """Integrate from t=0 to t1 with adaptive DOPRI5. Returns (y, steps, nfev, ok)."""
    nv = y0.shape[0]
    y = y0.copy()
    k = np.empty((7, nv))
    ynew = np.empty(nv)
    err = np.empty(nv)
    rhs(y, m, n, k[0])
    nfev = 1
    t = 0.0
    h = min(1e-3, abs(t1)) * np.sign(t1) if t1 != 0.0 else 0.0
    sgn = 1.0 if t1 >= 0 else -1.0
    steps = 0
    while sgn * (t1 - t) > 1e-15 * max(1.0, abs(t1)):
        if steps >= maxsteps:
            return y, steps, nfev, False
        if sgn * (t + h - t1) > 0:
            h = t1 - t
        if abs(h) > hmax:
            h = sgn * hmax
        _dopri5_step(y, h, m, n, k, ynew, err)
        nfev += 6
        en = _err_norm(y, ynew, err, rtol, atol)
        if en <= 1.0:
            t += h
            for i in range(nv):
                y[i] = ynew[i]
                k[0, i] = k[6, i]
            steps += 1
        fac = 0.9 * en ** (-0.2) if en > 0 else 5.0
        h *= min(5.0, max(0.2, fac))
    return y, steps, nfev, True


# ----------------------------------------------------------------------------------
# Fixed-step integrators (for the work-precision benchmark)
# ----------------------------------------------------------------------------------
@njit(cache=True)
def _accel_only(pos, m, n, a):
    for i in range(2 * n):
        a[i] = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            dx = pos[2 * j] - pos[2 * i]
            dy = pos[2 * j + 1] - pos[2 * i + 1]
            r2 = dx * dx + dy * dy
            inv3 = 1.0 / (r2 * np.sqrt(r2))
            a[2 * i] += m[j] * dx * inv3
            a[2 * i + 1] += m[j] * dy * inv3
            a[2 * j] -= m[i] * dx * inv3
            a[2 * j + 1] -= m[i] * dy * inv3


@njit(cache=True)
def fixed_integrate(y0, m, n, t1, nsteps, method):
    """method: 0 = RK4, 1 = velocity Verlet, 2 = Yoshida 4th-order symplectic.
    Returns (y, force_evaluations)."""
    n2 = 2 * n
    n4 = 4 * n
    y = y0.copy()
    h = t1 / nsteps
    nf = 0
    if method == 0:
        k1 = np.empty(n4); k2 = np.empty(n4); k3 = np.empty(n4); k4 = np.empty(n4)
        tmp = np.empty(n4)
        for _ in range(nsteps):
            rhs(y, m, n, k1)
            for i in range(n4): tmp[i] = y[i] + 0.5 * h * k1[i]
            rhs(tmp, m, n, k2)
            for i in range(n4): tmp[i] = y[i] + 0.5 * h * k2[i]
            rhs(tmp, m, n, k3)
            for i in range(n4): tmp[i] = y[i] + h * k3[i]
            rhs(tmp, m, n, k4)
            for i in range(n4):
                y[i] += h / 6.0 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i])
            nf += 4
        return y, nf
    a = np.empty(n2)
    if method == 1:
        _accel_only(y, m, n, a)
        for _ in range(nsteps):
            for i in range(n2):
                y[n2 + i] += 0.5 * h * a[i]
                y[i] += h * y[n2 + i]
            _accel_only(y, m, n, a)
            for i in range(n2):
                y[n2 + i] += 0.5 * h * a[i]
            nf += 1
        return y, nf + 1
    # Yoshida (1990) 4th order: composition of three leapfrog sub-steps
    w1 = 1.0 / (2.0 - 2.0 ** (1.0 / 3.0))
    w0 = 1.0 - 2.0 * w1
    c = np.array([w1 / 2, (w0 + w1) / 2, (w0 + w1) / 2, w1 / 2])
    d = np.array([w1, w0, w1])
    for _ in range(nsteps):
        for s in range(3):
            for i in range(n2):
                y[i] += c[s] * h * y[n2 + i]
            _accel_only(y, m, n, a)
            for i in range(n2):
                y[n2 + i] += d[s] * h * a[i]
            nf += 1
        for i in range(n2):
            y[i] += c[3] * h * y[n2 + i]
    return y, nf


# ----------------------------------------------------------------------------------
# Recurrence scan for the Suvakov-Dmitrasinovic family
# ----------------------------------------------------------------------------------
@njit(cache=True)
def _mismatch(s, s0):
    """min over relabellings and a global rotation of ||s - R P s0||. Returns (D, perm, theta)."""
    best = 1e300
    bp = 0
    bth = 0.0
    sq_s = 0.0
    for i in range(12):
        sq_s += s[i] * s[i]
    for p in range(6):
        C = 0.0
        S = 0.0
        sq_b = 0.0
        for blk in range(2):  # positions then velocities
            off = 6 * blk
            for i in range(3):
                ax = s[off + 2 * i]
                ay = s[off + 2 * i + 1]
                j = PERMS[p, i]
                bx = s0[off + 2 * j]
                by = s0[off + 2 * j + 1]
                C += bx * ax + by * ay
                S += bx * ay - by * ax
                sq_b += bx * bx + by * by
        d2 = sq_s + sq_b - 2.0 * np.sqrt(C * C + S * S)
        d = np.sqrt(max(d2, 0.0))
        if d < best:
            best = d
            bp = p
            bth = np.arctan2(S, C)
    return best, bp, bth


@njit(cache=True)
def _area(y):
    return (y[0] - y[4]) * (y[3] - y[5]) - (y[1] - y[5]) * (y[2] - y[4])


@njit(cache=True)
def _hermite(y0, f0, y1, f1, h, u, out):
    u2 = u * u
    u3 = u2 * u
    h00 = 2 * u3 - 3 * u2 + 1
    h10 = u3 - 2 * u2 + u
    h01 = -2 * u3 + 3 * u2
    h11 = u3 - u2
    for i in range(y0.shape[0]):
        out[i] = h00 * y0[i] + h10 * h * f0[i] + h01 * y1[i] + h11 * h * f1[i]


@njit(cache=True)
def scan_one(vx, vy, tmax, rtol, rmin, rmax, hmax, maxsteps, dthr, res):
    """Integrate one member of the family x=(-1,1,0), v=(v,v,-2v) and track the best
    syzygy (collinear) return. Fills res = [D, t_best, perm, theta, n_events, status, min_r, steps,
    t_first, perm_first, theta_first] where *_first is the earliest return with D < dthr (nan if none)."""
    m = np.ones(3)
    s0 = np.array([-1.0, 0.0, 1.0, 0.0, 0.0, 0.0, vx, vy, vx, vy, -2 * vx, -2 * vy])
    y = s0.copy()
    nv = 12
    k = np.empty((7, nv))
    ynew = np.empty(nv)
    err = np.empty(nv)
    mid = np.empty(nv)
    rhs(y, m, 3, k[0])
    t = 0.0
    h = 1e-3
    steps = 0
    best = 1e300
    tbest = 0.0
    pbest = 0
    thbest = 0.0
    nev = 0
    status = OK
    minr = 1e300
    tfirst = np.nan
    pfirst = 0
    thfirst = 0.0
    a_prev = 0.0
    have_prev = False
    while t < tmax:
        if steps >= maxsteps:
            status = MAXSTEPS
            break
        if t + h > tmax:
            h = tmax - t
        if h > hmax:
            h = hmax
        _dopri5_step(y, h, m, 3, k, ynew, err)
        en = _err_norm(y, ynew, err, rtol, 1e-12)
        if en <= 1.0:
            a_new = _area(ynew)
            if have_prev and a_prev * a_new < 0.0:
                lo, hi = 0.0, 1.0
                alo = a_prev
                for _ in range(60):
                    u = 0.5 * (lo + hi)
                    _hermite(y, k[0], ynew, k[6], h, u, mid)
                    am = _area(mid)
                    if alo * am <= 0.0:
                        hi = u
                    else:
                        lo = u
                        alo = am
                _hermite(y, k[0], ynew, k[6], h, 0.5 * (lo + hi), mid)
                d, p, th = _mismatch(mid, s0)
                nev += 1
                if d < dthr and np.isnan(tfirst):
                    tfirst = t + 0.5 * (lo + hi) * h
                    pfirst = p
                    thfirst = th
                if d < best:
                    best = d
                    tbest = t + 0.5 * (lo + hi) * h
                    pbest = p
                    thbest = th
            if not have_prev or abs(a_new) > 0.0:
                a_prev = a_new
                have_prev = True
            t += h
            for i in range(nv):
                y[i] = ynew[i]
                k[0, i] = k[6, i]
            steps += 1
            # termination checks
            for i in range(3):
                for j in range(i + 1, 3):
                    dx = y[2 * j] - y[2 * i]
                    dy = y[2 * j + 1] - y[2 * i + 1]
                    r = np.sqrt(dx * dx + dy * dy)
                    if r < minr:
                        minr = r
                    if r < rmin:
                        status = COLLISION
                    if r > rmax:
                        status = ESCAPE
            if status != OK:
                break
        fac = 0.9 * en ** (-0.2) if en > 0 else 5.0
        h *= min(5.0, max(0.2, fac))
    res[0] = best
    res[1] = tbest
    res[2] = pbest
    res[3] = thbest
    res[4] = nev
    res[5] = status
    res[6] = minr
    res[7] = steps
    res[8] = tfirst
    res[9] = pfirst
    res[10] = thfirst


@njit(parallel=True, cache=True)
def scan_grid(vxs, vys, tmax, rtol, rmin, rmax, hmax, maxsteps, dthr):
    """Batched scan over arbitrary (vx, vy) points. Returns (npts, 11) float64."""
    npts = vxs.shape[0]
    out = np.empty((npts, 11))
    for i in prange(npts):
        r = np.empty(11)
        scan_one(vxs[i], vys[i], tmax, rtol, rmin, rmax, hmax, maxsteps, dthr, r)
        for c in range(11):
            out[i, c] = r[c]
    return out
