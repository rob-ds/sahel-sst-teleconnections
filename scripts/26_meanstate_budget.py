#!/usr/bin/env python
"""S15 (supplementary to F8) — moisture-budget decomposition of the mean-state BIAS (basin × term).

Supplement to F8 (scripts/25_). The bias of the climatological moisture-flux convergence
`mfc_clim = −∇·(q̄V̄)` splits EXACTLY (Held&Soden06/Seager10) into:
    total  −∇·(q̄V̄)   =   thermo −∇·(V̄_obs·δq̄)  +  dynamic −∇·(q̄_obs·δV̄)
                          +  non-linear/2nd order −∇·(δV̄·δq̄)
(EXACT closure, "="; the 3rd term is the 2nd-order CROSS term δq̄·δV̄, not a transient eddy)
Each panel is an added-variable plot (partial regression): x = residual of the term's bias after
regressing out ACC; y = residual of fidelity (mechanism) after regressing out ACC → slope/
partial r = the contribution of THAT bias term CONTROLLING for SST skill.
Columns = basins, rows = terms.

Same visual language as Fig 7/8: size = lead, marker = basin, fill+grey edge =
robust mechanism (CI95 ∌ 0), 95% CI bars of fidelity propagated to residual space.

Reads interim/metrics/meanstate_bias.csv (scripts/24_meanstate_bias.py, with
b_mfc_thermo/dyn/trans).

Usage:
    python scripts/26_meanstate_budget.py                  # fidelity = mechanism (supp headline)
    python scripts/26_meanstate_budget.py --fidelity fp    # footprint m1_structure
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from sahelsst import config as C
from sahelsst.plotting import maps as MP
from sahelsst.analysis import mechanism as ME
from sahelsst.core import stats as ST

BASINS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}
BMK = {"PAC": "o", "ATL": "s", "MED": "^"}
LSZ = {1: 130, 2: 80, 3: 45}
N_BOOT, SEED = 1000, 0            # cluster bootstrap over systems, as scripts/29_rain_skill_a2.py
TERM = {"b_mfc": "total", "b_mfc_thermo": "thermodynamic", "b_mfc_dyn": "dynamic",
        "b_mfc_trans": "transient"}   # CSV names; the figure labels b_mfc_trans "cross term"
# rows = terms of the bias budget (total = thermo + dynamic + transient)
ROWS = [("b_mfc", "total\nδ(−∇·q̄V̄)"),
        ("b_mfc_thermo", "thermodynamic\n−∇·(V̄·δq̄)"),
        ("b_mfc_dyn", "dynamic\n−∇·(q̄·δV̄)"),
        ("b_mfc_trans", "cross term\n−∇·(δV̄·δq̄)")]
FID = {"mech": ("mech", "MECHANISM fidelity", ("mech_lo", "mech_hi")),
       "fp": ("fp", "footprint STRUCTURE fidelity", ("fp_lo", "fp_hi"))}


def _plet(ax, letter):
    """Panel letter (standard format): white box in the upper-left corner."""
    ax.text(0.04, 0.95, f"({letter})", transform=ax.transAxes, va="top", ha="left",
            fontsize=11, fontweight="bold", zorder=10,
            bbox=dict(boxstyle="square,pad=0.22", fc="white", ec="0.4", lw=0.6))


def _resid(y, x):
    x = np.asarray(x, float); y = np.asarray(y, float)
    A = np.vstack([x, np.ones_like(x)]).T
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    return y - A @ coef


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fidelity", choices=list(FID), default="mech")
    MP.add_output_args(ap, 600)
    args = ap.parse_args()
    cfg = C.load_config()
    fcol, flab, (lo_k, hi_k) = FID[args.fidelity]

    rec = list(csv.DictReader(open(C.data_dir("interim", cfg) / "metrics" / "meanstate_bias.csv")))
    stats = []
    nrow = len(ROWS)
    fig, axes = plt.subplots(nrow, 3, figsize=(14.5, 4.2 * nrow), sharey=True)

    for j, b in enumerate(BASINS):
        sub = [r for r in rec if r["basin"] == b]
        acc = [float(r["acc"]) for r in sub]
        y = [float(r[fcol]) for r in sub]
        ey = _resid(y, acc)
        pred = np.asarray(y, float) - ey
        c = COL[b]
        for i, (tk, tlab) in enumerate(ROWS):
            ax = axes[i, j]
            x = [float(r[tk]) for r in sub]
            ex = _resid(x, acc)
            ax.axhline(0, color="0.8", lw=.6); ax.axvline(0, color="0.8", lw=.6)
            for n, r in enumerate(sub):
                lead = int(r["lead"])
                if r.get(lo_k) not in (None, ""):
                    ax.plot([ex[n]] * 2, [float(r[lo_k]) - pred[n], float(r[hi_k]) - pred[n]],
                            color=c, lw=0.5, alpha=0.22, zorder=2)
                robust = (r.get("mech_robust") == "1") if args.fidelity == "mech" \
                    else ME.is_robust(r.get("fp_lo"))
                ax.scatter(ex[n], ey[n], marker=BMK[b], s=LSZ[lead],
                           facecolor=c if robust else "none",
                           edgecolors="0.25" if robust else c,
                           linewidths=0.8 if robust else 2.0, alpha=0.9, zorder=3)
            sl, ic = np.polyfit(ex, ey, 1)
            xx = np.linspace(ex.min(), ex.max(), 50)
            ax.plot(xx, sl * xx + ic, color="0.3", lw=1.5, ls="--", zorder=2)
            pr = np.corrcoef(ex, ey)[0, 1]
            A, X, Y = (np.asarray(v, float) for v in (acc, x, y))
            lo, hi = ST.cluster_bootstrap_ci([r["system"] for r in sub],
                                             lambda k: ST.partial_corr(X[k], Y[k], A[k]),
                                             n_boot=N_BOOT, seed=SEED)
            stats.append([TERM[tk], tk, b, len(sub), len({r["system"] for r in sub}), float(pr), lo, hi,
                          float(sl)])
            # "partial r" box in the upper RIGHT corner; panel letter upper left
            ax.text(0.96, 0.95, f"partial r | ACC = {pr:+.2f}\n95% CI [{lo:+.2f}, {hi:+.2f}]",
                    transform=ax.transAxes,
                    va="top", ha="right", fontsize=9, bbox=dict(boxstyle="round", fc="white",
                    ec=c, alpha=0.9))
            _plet(ax, "abcdefghijkl"[i * 3 + j])
            if i == 0:
                ax.set_title(b, fontsize=13, color=c, fontweight="bold", pad=8)
            if j == 0:
                ax.annotate(tlab, xy=(-0.30, 0.5), xycoords="axes fraction", rotation=90,
                            ha="center", va="center", fontsize=10, fontweight="bold", color="0.2")
            if i == nrow - 1:
                ax.set_xlabel("mean-state bias amplitude  (residual | ACC)", fontsize=9)

    # pooled row per term (CSV only): residuals on ACC over all cells, clusters = systems
    A = np.array([float(r["acc"]) for r in rec]); Y = np.array([float(r[fcol]) for r in rec])
    ey = _resid(Y, A)
    for tk, _ in ROWS:
        X = np.array([float(r[tk]) for r in rec]); ex = _resid(X, A)
        lo, hi = ST.cluster_bootstrap_ci([r["system"] for r in rec],
                                         lambda k: ST.partial_corr(X[k], Y[k], A[k]), n_boot=N_BOOT, seed=SEED)
        stats.append([TERM[tk], tk, "POOLED", len(rec), len({r["system"] for r in rec}),
                      float(np.corrcoef(ex, ey)[0, 1]), lo, hi, float(np.polyfit(ex, ey, 1)[0])])
    out_csv = (C.data_dir("interim", cfg) / "metrics" /
               f"figS16_stats{'' if args.fidelity == 'mech' else '_' + args.fidelity}.csv")
    with open(out_csv, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["term", "column", "basin", "n", "n_systems", "partial_r", "ci_lo", "ci_hi", "slope"])
        for row in stats:
            w.writerow([repr(float(v)) if isinstance(v, (float, np.floating)) else v for v in row])
    print(f"OK -> {out_csv}")

    # leave-one-system-out sensitivity of every term's partial r | ACC (per basin and pooled)
    full = {(s[1], s[2]): s[5] for s in stats}
    loso = []
    for tk, _ in ROWS:
        for scope in BASINS + ("POOLED",):
            sub = rec if scope == "POOLED" else [r for r in rec if r["basin"] == scope]
            res = ST.leave_one_cluster_out([r["system"] for r in sub], [float(r[tk]) for r in sub],
                                           [float(r[fcol]) for r in sub], [float(r["acc"]) for r in sub],
                                           n_boot=N_BOOT, seed=SEED)
            loso += [[TERM[tk], tk, scope, d, n, ns, r_, lo_, hi_, r_ - full[(tk, scope)]]
                     for d, n, ns, r_, lo_, hi_ in res]
    loso_csv = out_csv.with_name(out_csv.name.replace("figS16_stats", "figS16_loso"))
    with open(loso_csv, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["term", "column", "basin", "dropped_system", "n", "n_systems", "partial_r",
                    "ci_lo", "ci_hi", "delta_r"])
        for row in loso:
            w.writerow([repr(float(v)) if isinstance(v, (float, np.floating)) else v for v in row])
    print(f"OK -> {loso_csv}")

    # headroom on the shared y axis so the two-line partial-r box never covers the highest points
    ylo, yhi = axes[0, 0].get_ylim()
    axes[0, 0].set_ylim(ylo, yhi + 0.20 * (yhi - ylo))

    fig.text(0.045, 0.5, f"{flab}  (residual | ACC)", rotation=90, va="center", ha="center",
             fontsize=11)
    # shared legend below, one row, no frame; improved items (filled/open as F7/F8)
    handles = ([Line2D([], [], marker="o", color="0.5", ls="", ms=np.sqrt(LSZ[l]), label=f"lead {l}")
                for l in (1, 2, 3)] +
               [Line2D([], [], marker="o", mfc="0.35", mec="k", mew=1.0, ls="", ms=10,
                       label="filled: robust mech (95% CI ∌ 0)"),
                Line2D([], [], marker="o", mfc="none", mec="0.35", mew=2.2, ls="", ms=10,
                       label="open: CI crosses 0"),
                Line2D([], [], color="0.3", ls="--", label="partial fit | ACC")])
    fig.legend(handles=handles, fontsize=9, loc="lower center", ncol=len(handles), frameon=False,
               bbox_to_anchor=(0.5, 0.005), handletextpad=0.5, columnspacing=1.4)
    # no embedded title: the figure number lives only in the manuscript caption
    fig.tight_layout(rect=(0.06, 0.035, 1, 0.99))
    out = MP.figure_dir(args) / f"figS15_budget_{args.fidelity}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=args.dpi, bbox_inches="tight")
    print(f"OK -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
