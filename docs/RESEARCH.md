# The problem

The original simulator animates eight periodic three-body orbits and annotates each with a
"stable range" of 4th-body masses. Those annotations have no stated protocol (where is the
4th body? what is "stable"? for how long?), no error bars, and no link to the orbit's dynamics.
This project turns that into a measurable question.

> **Q.** In the two-parameter Šuvakov–Dmitrašinović (SD) family of equal-mass, zero-angular-momentum
> initial conditions `x = (-1, 1, 0)`, `v = (v, v, -2v)`:
> 1. How many distinct periodic orbits can a *certified* automated search recover, at what cost,
>    and how does recall depend on grid resolution and time horizon?
> 2. Does the orbit's **linear stability** (Floquet multipliers) predict its **robustness to a
>    fourth body**?

Both parts are engineering problems with falsifiable outcomes, not visualisations.

## Why it is hard

| Difficulty | Consequence | How it is handled |
|---|---|---|
| Chaos + close encounters | Basins of periodic orbits shrink exponentially with period; global integration error is amplified ~10⁴ inside an encounter | Adaptive stepping, collision/ejection termination, error-amplification-scaled acceptance thresholds, a *conditional* tier |
| Symmetry | The same orbit appears rescaled, relabelled, rotated, mirrored, entered from different syzygies, or as a multiple of its period | Mismatch metric minimised over relabellings × rotation; primitive-period reduction; scale- and phase-invariant fingerprint (scaled period, Floquet spectrum) |
| Trivial Floquet multipliers | 4 of 8 multipliers equal 1 and sit in Jordan blocks, so "the 4 closest to 1" is unreliable near bifurcations | Exact deflation: restrict to ker(dE, dL), quotient out the flow and rotation vectors |
| Scale | 10⁶ trajectories, each ~10³–10⁴ adaptive steps | numba `prange` kernel; deterministic across thread counts (tested) |
| Unverifiable claims | "It converged" is not evidence | Independent integrator, tolerance-convergence test, multi-period persistence, symplecticity, published-value checks |

## Hypotheses (decided before running)

* **H0 (validation).** The pipeline recovers the figure-8 period to ≥ 8 digits and classifies
  figure-8 as linearly stable and butterfly-I, goggles as unstable. *Passed — see tests.*
* **H1.** For linearly unstable orbits, 4th-body disruption time obeys
  `τ(μ) ≈ (T / ln λ_max) · ln(C/μ)`. Predictions: (a) τ at fixed μ is rank-anti-correlated with
  the growth rate σ = ln λ_max / T; (b) the fitted slope dτ/d ln(1/μ) equals 1/σ;
  (c) stable orbits survive far longer than unstable ones.
* **H2.** Recall of known orbits increases monotonically with grid resolution and is limited by
  basin width, not integration accuracy.

H1 can fail: close encounters make the perturbation growth non-exponential, and a stable orbit can
still be destroyed by a resonance with the perturber.

## 4th-body protocol

Mass `μ ∈ [10⁻⁵, 10⁻²]` (log grid); radius ρ ∈ {3, 5}; 6 polar angles; both circulation
directions; circular speed about the interior mass; barycentric frame. *Disrupted* the first time
any pair among the original three exceeds 3 × the unperturbed maximum separation (or two
approach within 10⁻⁵). Horizon 100 periods; survivors are right-censored.

## Threats to validity (honest list)

* Search covers only the SD slice (equal masses, L = 0, collinear start) and `T ≤ 30` time units
  in the headline run. Longer orbits (e.g. bumblebee, T = 63.5) need a separate run.
* The catalogue is **not** compared against the Li–Liao catalogue of ~10⁴ orbits: no network
  access to that data was used. "New" orbits are therefore only *candidates*.
* "Certified" is numerical, not rigorous (no interval arithmetic). Close-encounter orbits are
  flagged `conditional`.
* The 4th-body outcome depends on the chosen placement distribution and the disruption cut (3×);
  the study reports sensitivity, not a single universal "stable range".
