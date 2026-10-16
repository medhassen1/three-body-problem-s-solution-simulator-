"""Render docs/figures/*.png from runs/. Two categorical colours (stable/unstable), no rainbow."""
import json
import pickle
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from threebody import search as Q  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "figures"
OUT.mkdir(parents=True, exist_ok=True)
INK, MUTED, GRID = "#1f2328", "#59636e", "#e6e8eb"
STABLE, UNSTABLE = "#2a6fdb", "#d9622b"
plt.rcParams.update({
    "font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
    "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "figure.dpi": 140,
    "savefig.bbox": "tight",
})


def fig_map(run="n1000"):
    d = pickle.load(open(ROOT / "runs" / run / "scan.pkl", "rb"))
    cols = d["scan"]["cols"]
    ax = d["scan"]["axis"]
    D = np.where(cols[..., 5] == 0, cols[..., 0], np.nan)
    orbs = Q.load_orbits(str(ROOT / "runs" / run / "orbits.json"))
    f, a = plt.subplots(figsize=(6.2, 5.6))
    im = a.pcolormesh(ax, ax, np.log10(np.clip(D.T, 1e-6, None)), cmap="Greys_r", shading="auto")
    for s, lab in (("stable", "linearly stable"), ("unstable", "linearly unstable")):
        sel = [o for o in orbs if o.stability == s]
        a.scatter([o.vx for o in sel], [o.vy for o in sel], s=22,
                  c=STABLE if s == "stable" else UNSTABLE, edgecolor="white", linewidth=0.6,
                  label=f"{lab} ({len(sel)})", zorder=3)
    a.set_xlabel("v$_x$")
    a.set_ylabel("v$_y$")
    a.grid(False)
    a.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.9)
    f.colorbar(im, label="log$_{10}$ best return mismatch (white = collision/ejection)")
    a.set_title("Return-mismatch map and certified orbits", loc="left")
    f.savefig(OUT / "mismatch_map.png")
    plt.close(f)


def fig_catalogue(run="n1000"):
    orbs = Q.load_orbits(str(ROOT / "runs" / run / "orbits.json"))
    f, a = plt.subplots(figsize=(6.4, 4))
    for s in ("stable", "unstable"):
        sel = [o for o in orbs if o.stability == s]
        a.scatter([o.scaled_period for o in sel], [max(o.lyapunov_per_period, 1e-3) for o in sel],
                  c=STABLE if s == "stable" else UNSTABLE, s=22, label=s)
    a.set_yscale("log")
    a.set_xlabel("scaled period T|E|$^{3/2}$")
    a.set_ylabel("ln max|λ| per period (floor 1e-3 = stable)")
    a.legend(frameon=False)
    a.set_title("Instability rate vs scaled period", loc="left")
    f.savefig(OUT / "catalogue.png")
    plt.close(f)


def fig_yield():
    ns, cnt = [], []
    for n in (100, 200, 400, 1000):
        p = ROOT / "runs" / f"n{n}" / "orbits.json"
        if p.exists():
            ns.append(n)
            cnt.append(len(Q.load_orbits(str(p))))
    f, a = plt.subplots(figsize=(5.2, 3.6))
    a.plot(ns, cnt, "o-", color=STABLE)
    a.set_xscale("log")
    a.set_xlabel("grid resolution n (n² trajectories)")
    a.set_ylabel("unique certified orbits")
    a.set_title("Yield vs resolution", loc="left")
    f.savefig(OUT / "yield.png")
    plt.close(f)


def fig_bench():
    b = json.load(open(ROOT / "runs" / "bench.json"))
    f, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    sc = b["scaling"]
    t = [r["threads"] for r in sc]
    ax[0].plot(t, [r["speedup"] for r in sc], "o-", color=STABLE, label="measured")
    ax[0].plot(t, t, "--", color=MUTED, label="ideal")
    ax[0].legend(frameon=False)
    ax[0].set_xlabel("threads")
    ax[0].set_ylabel("speedup")
    ax[0].set_title("Scan scaling", loc="left")
    if "work_precision" in b:
        rows = b["work_precision"]["rows"]
        names = sorted({r["method"] for r in rows})
        pal = ["#2a6fdb", "#d9622b", "#1b9e77", "#7570b3", "#a6761d"]
        for nm, c in zip(names, pal):
            rr = sorted([r for r in rows if r["method"] == nm], key=lambda r: r["wall"])
            ax[1].loglog([r["wall"] for r in rr], [max(r["err"], 1e-16) for r in rr], "o-",
                         ms=3, color=c, label=nm)
        ax[1].set_xlabel("wall time (s)")
        ax[1].set_ylabel("final-state error")
        ax[1].legend(frameon=False, fontsize=8)
        ax[1].set_title("Work–precision, figure-8 × 10 periods", loc="left")
    f.savefig(OUT / "bench.png")
    plt.close(f)


def fig_robust():
    r = json.load(open(ROOT / "runs" / "robustness.json"))
    k = int(np.argmin(np.abs(np.log10(r["mus"]) + 3)))
    f, a = plt.subplots(figsize=(6.2, 4))
    for row in r["rows"]:
        c = STABLE if row["stability"] == "stable" else UNSTABLE
        a.scatter(max(row["sigma"], 1e-4), row["median_tau"][k] / row["T"], c=c, s=22)
    a.set_xscale("log")
    a.set_yscale("log")
    a.set_xlabel("growth rate σ = ln max|λ| / T (floor 1e-4 = stable)")
    a.set_ylabel(f"median survival (periods), μ={r['mus'][k]:.0e}")
    a.set_title("Does linear stability predict 4th-body survival?", loc="left")
    f.savefig(OUT / "robustness.png")
    plt.close(f)


if __name__ == "__main__":
    for fn in (fig_map, fig_catalogue, fig_yield, fig_bench, fig_robust):
        try:
            fn()
        except FileNotFoundError as e:
            print("skip", fn.__name__, e)
