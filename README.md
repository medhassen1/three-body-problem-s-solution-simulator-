# threebody-lab

Large-scale search, certification and robustness analysis of periodic planar three-body orbits.
It grew out of an interactive JavaScript simulator of the Šuvakov–Dmitrašinović solutions
(still in this repo: `index.html`, `script.js`, `styles.css`, see [docs/WEB_SIMULATOR.md](docs/WEB_SIMULATOR.md))
and turns its hard-coded presets and unsourced "stable 4th-body range" claims into a measurable
research-engineering problem. Read **[docs/RESEARCH.md](docs/RESEARCH.md)** for the question and
**[docs/RESULTS.md](docs/RESULTS.md)** for the numbers.

## Headline results (10⁶-trajectory run)

* 10⁶ trajectories scanned in 257 s → **43 certified distinct periodic orbits**; 7 of the 8
  presets from the original simulator are rediscovered automatically (bumblebee needs a longer horizon).
* Figure-8 period reproduced to 9 digits (6.32591398); stability verdicts come from exact Floquet
  multipliers, not labels.
* Linear stability **does** predict robustness to a 4th body: P(survive 100 periods at μ = 10⁻³)
  is 0.70 for stable vs 0.07 for unstable orbits; disruption-time slope matches the Floquet
  prediction (median ratio 1.01, IQR 0.68–1.60).
* Honest limits: parallel scaling is only 3.8× on 10 threads; nothing claimed as a new orbit.

## Pipeline

```
grid of (vx, vy) ──scan_grid (numba, parallel)──► return-mismatch map
      └─ local minima ──Newton/LM + variational eqs──► refined orbit
            └─ primitive-period reduction ──► certify ──► de-duplicate (scale-invariant fingerprint)
                                               │
          independent DOP853 closure · tolerance convergence · multi-period persistence
          symplectic monodromy · exact Floquet deflation  ──► certified / conditional / rejected
                                               ▼
                     4th-body survival study (H1: tau ~ (T/ln λ) ln(C/μ))
```

## Use

```bash
uv venv --python 3.12 .venv && uv pip install --python .venv/bin/python -e ".[dev]"
.venv/bin/python -m pytest                      # 15 physics/numerics tests
.venv/bin/tbl search --n 400 --out runs/n400    # scan + refine + certify
.venv/bin/tbl robustness --orbits runs/n400/orbits.json
.venv/bin/tbl bench
experiments/run_all.sh                          # reproduces docs/RESULTS.md
```

```python
from threebody import systems as S, refine as R
r = R.refine(*S.PRESETS["figure8"], 6.32589, (0, 1, 2), 0.0)
c = R.certify(r)
c.tier, c.stability, c.multipliers
```

## Layout

`src/threebody/` — `kernels` (numba DOPRI5, STM, scan), `refine` (shooting, certification),
`search`, `perturb`, `study`, `bench`, `cli`. `tests/` — regression tests against exact results.
`runs/` — committed JSON results (scan pickles are git-ignored).
