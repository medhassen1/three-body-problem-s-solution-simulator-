"""Command line interface: ``tbl <command>``."""
from __future__ import annotations

import argparse
import json
import pickle
from pathlib import Path


def _cmd_search(a):
    from . import search as Q

    cfg = Q.ScanConfig(n=a.n, tmax=a.tmax, vmax=a.vmax)
    out, cands, orbits = Q.run_pipeline(cfg, thresh=a.thresh, workers=a.workers,
                                        max_candidates=a.max_candidates)
    uniq = Q.dedupe(orbits)
    d = Path(a.out)
    d.mkdir(parents=True, exist_ok=True)
    Q.save_orbits(uniq, str(d / "orbits.json"))
    with open(d / "scan.pkl", "wb") as f:
        pickle.dump(dict(cfg=cfg.__dict__, scan=out, candidates=cands, n_refined=len(orbits)), f)
    nc = sum(o.tier == "certified" for o in uniq)
    print(f"{len(cands)} candidates -> {len(orbits)} accepted -> {len(uniq)} unique orbits "
          f"({nc} certified, {len(uniq) - nc} conditional); scan {out['wall']:.0f}s "
          f"({cfg.n ** 2 / out['wall']:,.0f} traj/s)")
    print(f"written to {d}/")


def _cmd_bench(a):
    from . import bench

    res = dict(scaling=bench.scaling(n=a.n))
    if not a.no_wp:
        res["work_precision"] = bench.work_precision()
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    with open(a.out, "w") as f:
        json.dump(res, f, indent=1)
    for r in res["scaling"]:
        print(f"threads={r['threads']:2d}  {r['rate']:9,.0f} traj/s  speedup x{r['speedup']:.2f}")


def _cmd_robust(a):
    from . import search as Q
    from . import study

    orbits = Q.load_orbits(a.orbits)
    res = study.robustness_study(orbits, n_periods=a.periods, limit=a.limit)
    with open(a.out, "w") as f:
        json.dump(res, f, indent=1)
    print(json.dumps(res["summary"], indent=1))


def main(argv=None):
    p = argparse.ArgumentParser(prog="tbl", description=__doc__)
    sub = p.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("search", help="scan the SD family and certify periodic orbits")
    s.add_argument("--n", type=int, default=400)
    s.add_argument("--tmax", type=float, default=30.0)
    s.add_argument("--vmax", type=float, default=1.0)
    s.add_argument("--thresh", type=float, default=0.2)
    s.add_argument("--workers", type=int, default=None)
    s.add_argument("--max-candidates", type=int, default=None)
    s.add_argument("--out", default="runs/search")
    s.set_defaults(fn=_cmd_search)
    b = sub.add_parser("bench", help="integrator work-precision and scan scaling")
    b.add_argument("--n", type=int, default=120)
    b.add_argument("--no-wp", action="store_true")
    b.add_argument("--out", default="runs/bench.json")
    b.set_defaults(fn=_cmd_bench)
    r = sub.add_parser("robustness", help="4th-body survival study over a catalogue")
    r.add_argument("--orbits", default="runs/search/orbits.json")
    r.add_argument("--periods", type=int, default=100)
    r.add_argument("--limit", type=int, default=None)
    r.add_argument("--out", default="runs/robustness.json")
    r.set_defaults(fn=_cmd_robust)
    a = p.parse_args(argv)
    a.fn(a)


if __name__ == "__main__":
    main()
