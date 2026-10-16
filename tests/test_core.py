"""Physics and numerics regression tests. Reference values are exact published results or
mathematical identities, not outputs of this code."""
import numpy as np
import pytest

from threebody import kernels as K
from threebody import perturb as P
from threebody import refine as R
from threebody import search as Q
from threebody import systems as S

M = S.masses()

# Moore/Chenciner-Montgomery figure-8, period to 9 digits (Simo 2002 / Kapela & Simo 2007).
FIG8_T = 6.32591398


@pytest.fixture(scope="module")
def fig8():
    return R.refine(*S.PRESETS["figure8"], 6.32589, (0, 1, 2), 0.0)


def test_sd_state_has_zero_momentum_and_angular_momentum():
    y = S.sd_state(0.3, 0.2)
    assert np.allclose((y[:6].reshape(3, 2)).sum(0), 0)
    assert np.allclose((y[6:].reshape(3, 2)).sum(0), 0)
    assert S.angular_momentum(y) == pytest.approx(0.0, abs=1e-15)


def test_two_body_kepler_period():
    # equal masses 1, separation 2, circular: omega^2 = (m1+m2)/a^3 with a = 2 -> T = 2*pi*sqrt(a^3/2)
    a = 2.0
    v = 0.5 * np.sqrt(2.0 / a)  # each body at radius a/2
    y0 = np.array([-1, 0, 1, 0, 0, v, 0, -v], float)
    T = 2 * np.pi * np.sqrt(a**3 / 2.0)
    y, *_ = K.integrate(y0, np.ones(2), 2, T, 1e-13, 1e-15, 0.05, 10**6)
    assert np.linalg.norm(y - y0) < 1e-9


def test_energy_and_angular_momentum_conserved():
    y0 = S.sd_state(*S.PRESETS["butterfly1"])
    y, *_ = K.integrate(y0, M, 3, 20.0, 1e-12, 1e-14, 0.05, 10**6)
    assert abs(S.total_energy(y) - S.total_energy(y0)) < 1e-9
    assert abs(S.angular_momentum(y)) < 1e-9


def test_figure8_period_and_energy(fig8):
    assert fig8.converged and fig8.residual < 1e-12
    assert fig8.T == pytest.approx(FIG8_T, abs=1e-8)
    assert fig8.energy == pytest.approx(-1.287142, abs=1e-6)


def test_time_reversibility():
    y0 = S.sd_state(*S.PRESETS["goggles"])
    y1, *_ = K.integrate(y0, M, 3, 5.0, 1e-13, 1e-15, 0.05, 10**6)
    flip = np.concatenate([y1[:6], -y1[6:]])
    y2, *_ = K.integrate(flip, M, 3, 5.0, 1e-13, 1e-15, 0.05, 10**6)
    back = np.concatenate([y2[:6], -y2[6:]])
    assert np.linalg.norm(back - y0) < 1e-8


def test_stm_matches_finite_differences():
    y0 = S.sd_state(0.3, 0.2)
    _, Phi = R.flow_stm(y0, 2.0)
    eps = 1e-6
    for col in (1, 6, 9):
        d = np.zeros(12)
        d[col] = eps
        yp, *_ = K.integrate(y0 + d, M, 3, 2.0, 1e-13, 1e-15, 0.05, 10**6)
        ym, *_ = K.integrate(y0 - d, M, 3, 2.0, 1e-13, 1e-15, 0.05, 10**6)
        assert np.allclose((yp - ym) / (2 * eps), Phi[:, col], atol=1e-6, rtol=1e-6)


def test_monodromy_is_symplectic(fig8):
    _, Phi = R.flow_stm(fig8.state(), fig8.T)
    assert np.linalg.norm(Phi.T @ R._J12 @ Phi - R._J12) < 1e-8


def test_figure8_is_linearly_stable_and_certified(fig8):
    c = R.certify(fig8)
    assert c.tier == "certified"
    assert c.stability == "stable"
    assert np.allclose(np.abs(c.multipliers), 1.0, atol=1e-8)
    # nontrivial multipliers of a symplectic map come in reciprocal pairs
    assert c.reciprocity_defect < 1e-8
    # the elliptic pair has rotation angle ~0.0529 rad (Roberts 2007: figure-8 is linearly stable)
    angles = sorted(abs(np.angle(c.multipliers)))
    assert angles[0] == pytest.approx(0.0529, abs=1e-3)


def test_butterfly_and_goggles_are_linearly_unstable():
    for name, T0 in (("butterfly1", 6.2347), ("goggles", 10.4649)):
        r = R.refine(*S.PRESETS[name], T0, (0, 1, 2), 0.0)
        c = R.certify(r)
        assert c.tier != "rejected"
        assert c.stability == "unstable" and c.max_multiplier > 1.5


def test_figure8_cyclic_symmetry_reduces_to_third_period(fig8):
    r = R.refine(fig8.vx, fig8.vy, fig8.T / 3, (1, 2, 0), 0.0)
    assert r.converged and r.T == pytest.approx(fig8.T / 3, abs=1e-9)
    assert R.cycle_order((1, 2, 0), 0.0) == 3
    c = R.certify(r)
    # multipliers of the full cycle are the cubes of those of the T/3 return map
    full = R.certify(fig8)
    a = np.sort(np.angle(c.full_multipliers))
    b = np.sort(np.angle(full.multipliers))
    assert np.allclose(a, b, atol=1e-6)


def test_scan_recovers_figure8_return():
    res = np.empty(11)
    K.scan_one(*S.PRESETS["figure8"], 20.0, 1e-9, 1e-3, 50.0, 0.1, 10**6, 0.1, res)
    assert res[5] == K.OK and res[0] < 1e-4
    assert res[1] == pytest.approx(FIG8_T, abs=1e-3)


def test_scan_is_deterministic_across_thread_counts():
    import numba
    vx = np.linspace(0.1, 0.6, 40)
    vy = np.linspace(0.1, 0.6, 40)
    args = (10.0, 1e-9, 1e-3, 50.0, 0.1, 10**6, 0.1)
    old = numba.get_num_threads()
    numba.set_num_threads(1)
    a = K.scan_grid(vx, vy, *args)
    numba.set_num_threads(old)
    b = K.scan_grid(vx, vy, *args)
    assert np.array_equal(a, b, equal_nan=True)


def test_grid_local_minima_finder():
    D = np.ones((6, 6))
    D[2, 3] = 0.01
    D[4, 4] = 0.5
    idx = Q.local_minima(D, 0.2)
    assert idx.tolist() == [[2, 3]]


def test_mismatch_is_invariant_to_rotation_and_relabelling():
    s0 = S.sd_state(0.3, 0.2)
    s = S.relabel_rotate(s0, (2, 0, 1), 0.7)
    d, perm, th = K._mismatch(s, s0)
    assert d < 1e-12


def test_fourth_body_robustness_ordering():
    """Figure-8 survives a light perturber that destroys goggles (protocol in perturb.py)."""
    proto = P.Protocol(n_periods=20, n_phi=4)
    out = {}
    for name, T0 in (("figure8", 6.32589), ("goggles", 10.4649)):
        r = R.refine(*S.PRESETS[name], T0, (0, 1, 2), 0.0)
        s0 = r.state()
        _, rmax = P.pair_range(s0, r.T)
        res = P.survival(s0, r.T, rmax, [1e-3], proto)
        out[name] = P.survival_probability(res, [1e-3])[0]
    assert out["figure8"] > 0.9 and out["goggles"] < 0.1
