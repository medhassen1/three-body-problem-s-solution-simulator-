"""Does linear (Floquet) stability predict robustness to a fourth body?

Hypothesis H1 (falsifiable)
    For a linearly unstable orbit with largest multiplier ``lam`` and period ``T`` a
    perturbation of relative size ``eps ~ mu`` grows like ``eps * lam**(t/T)``, so the
    disruption time satisfies  ``tau(mu) ~ (T / ln lam) * ln(C / mu)``.
    Predictions: (a) tau at fixed mu is rank-anti-correlated with the growth rate
    ``sigma = ln(lam)/T``; (b) the slope  d tau / d ln(1/mu)  equals ``1/sigma``;
    (c) linearly stable orbits survive far longer than unstable ones at the same mu.
"""
from __future__ import annotations

import numpy as np
from scipy import stats

from . import perturb as P
from .search import Orbit
from . import systems as S

MUS = tuple(float(x) for x in np.logspace(-5, -2, 7))


def _orbit_row(o: Orbit, proto: P.Protocol, mus):
    s0 = S.sd_state(o.vx, o.vy)
    rmin, rmax = P.pair_range(s0, o.T)
    res = P.survival(s0, o.T, rmax, mus, proto)
    med_tau = []
    p_surv = []
    for mu in mus:
        sel = res["mu"] == mu
        med_tau.append(float(np.median(res["tau"][sel])))
        p_surv.append(float(np.mean(res["status"][sel] == P.SURVIVED)))
    sigma = float(np.log(max(o.max_multiplier, 1.0)) / o.T)
    # slope of median tau against ln(1/mu) over uncensored points
    x = np.log(1.0 / np.array(mus))
    y = np.array(med_tau)
    ok = y < 0.98 * res["horizon"]
    slope = float(np.polyfit(x[ok], y[ok], 1)[0]) if ok.sum() >= 3 else None
    return dict(vx=o.vx, vy=o.vy, T=o.T, scaled_period=o.scaled_period, stability=o.stability,
                tier=o.tier, max_multiplier=o.max_multiplier, sigma=sigma, rmin=rmin, rmax=rmax,
                min_r=o.min_r, horizon=res["horizon"], mus=list(mus), median_tau=med_tau,
                p_survive=p_surv, slope=slope,
                predicted_slope=(1.0 / sigma if sigma > 0 else None))


def robustness_study(orbits: list[Orbit], n_periods: int = 100, limit: int | None = None,
                     mus=MUS, proto: P.Protocol | None = None):
    proto = proto or P.Protocol(n_periods=n_periods)
    orbits = [o for o in orbits if o.stability != "indeterminate"]
    orbits = sorted(orbits, key=lambda o: o.scaled_period)[:limit]
    rows = [_orbit_row(o, proto, mus) for o in orbits]
    return dict(protocol=proto.__dict__, mus=list(mus), rows=rows, summary=summarize(rows, mus))


def summarize(rows, mus):
    out = {"n_orbits": len(rows)}
    stable = [r for r in rows if r["stability"] == "stable"]
    unstable = [r for r in rows if r["stability"] == "unstable"]
    out["n_stable"], out["n_unstable"] = len(stable), len(unstable)
    k = int(np.argmin(np.abs(np.log10(mus) + 3)))  # mu closest to 1e-3
    out["mu_ref"] = mus[k]
    if stable:
        out["P_survive_stable"] = float(np.mean([r["p_survive"][k] for r in stable]))
    if unstable:
        out["P_survive_unstable"] = float(np.mean([r["p_survive"][k] for r in unstable]))
    if len(unstable) >= 4:
        sig = np.array([r["sigma"] for r in unstable])
        tau = np.array([r["median_tau"][k] / r["T"] for r in unstable])
        rho, pval = stats.spearmanr(np.log(sig), np.log(tau))
        out["spearman_sigma_vs_tau_periods"] = dict(rho=float(rho), p=float(pval), n=len(unstable))
        tau_t = np.array([r["median_tau"][k] for r in unstable])
        rho2, p2 = stats.spearmanr(np.log(sig), np.log(tau_t))
        out["spearman_sigma_vs_tau_time"] = dict(rho=float(rho2), p=float(p2), n=len(unstable))
        ratios = [r["slope"] / r["predicted_slope"] for r in unstable
                  if r["slope"] is not None and r["predicted_slope"]]
        if ratios:
            out["slope_ratio_measured_over_predicted"] = dict(
                median=float(np.median(ratios)), q25=float(np.percentile(ratios, 25)),
                q75=float(np.percentile(ratios, 75)), n=len(ratios))
    return out
