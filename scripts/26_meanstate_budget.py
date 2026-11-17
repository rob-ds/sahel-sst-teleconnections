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
import matplotlib.transforms as mtransforms
from matplotlib.lines import Line2D

from sahelsst import config as C
from sahelsst.plotting import maps as MP
from sahelsst.plotting import style as STY
from sahelsst.analysis import mechanism as ME
from sahelsst.core import stats as ST

BASINS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}
BMK = {"PAC": "o", "ATL": "s", "MED": "^"}
LSZ = {1: 30, 2: 18, 3: 10}       # size = lead, as F8 (25_)
N_BOOT, SEED = 1000, 0            # cluster bootstrap over systems, as scripts/29_rain_skill_a2.py
TERM = {"b_mfc": "total", "b_mfc_thermo": "thermodynamic", "b_mfc_dyn": "dynamic",
        "b_mfc_trans": "transient"}   # CSV names; the figure labels b_mfc_trans "cross term"
# rows = terms of the bias budget (total = thermo + dynamic + transient)
# (mathtext: the combining macron of q̄/V̄ is misplaced in Arial-metric fonts at print size)
ROWS = [("b_mfc", "total\n" r"$\delta(-\nabla\!\cdot\bar{q}\bar{V})$"),
        ("b_mfc_thermo", "thermodynamic\n" r"$-\nabla\!\cdot(\bar{V}\cdot\delta\bar{q})$"),
        ("b_mfc_dyn", "dynamic\n" r"$-\nabla\!\cdot(\bar{q}\cdot\delta\bar{V})$"),
        ("b_mfc_trans", "cross term\n" r"$-\nabla\!\cdot(\delta\bar{V}\cdot\delta\bar{q})$")]
FID = {"mech": ("mech", "MECHANISM fidelity", ("mech_lo", "mech_hi")),
       "fp": ("fp", "footprint STRUCTURE fidelity", ("fp_lo", "fp_hi"))}


def _resid(y, x):
    x = np.asarray(x, float); y = np.asarray(y, float)
    A = np.vstack([x, np.ones_like(x)]).T
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    return y - A @ coef


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fidelity", choices=list(FID), default="mech")
    MP.add_output_args(ap, STY.DPI)
    args = ap.parse_args()
    STY.apply()
    cfg = C.load_config()
    fcol, flab, (lo_k, hi_k) = FID[args.fidelity]

    rec = list(csv.DictReader(open(C.data_dir("interim", cfg) / "metrics" / "meanstate_bias.csv")))
    stats = []
    nrow = len(ROWS)
    fig, axes = plt.subplots(nrow, 3, figsize=STY.size(STY.FULL_W, 205), sharey=True)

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
            ax.axhline(0, color="0.8", lw=STY.LW_GRID); ax.axvline(0, color="0.8", lw=STY.LW_GRID)
            for n, r in enumerate(sub):
                lead = int(r["lead"])
                if r.get(lo_k) not in (None, ""):
                    ax.plot([ex[n]] * 2, [float(r[lo_k]) - pred[n], float(r[hi_k]) - pred[n]],
                            color=c, lw=0.4, alpha=0.3, zorder=2)
                robust = (r.get("mech_robust") == "1") if args.fidelity == "mech" \
                    else ME.is_robust(r.get("fp_lo"))
                ax.scatter(ex[n], ey[n], marker=BMK[b], s=LSZ[lead],
                           facecolor=c if robust else "none",
                           edgecolors="0.25" if robust else c,
                           linewidths=STY.LW_EDGE if robust else 0.9, alpha=0.9, zorder=3)
            sl, ic = np.polyfit(ex, ey, 1)
            xx = np.linspace(ex.min(), ex.max(), 50)
            ax.plot(xx, sl * xx + ic, color="0.3", lw=0.9, ls="--", zorder=2)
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
                    va="top", ha="right", fontsize=STY.FS_ANNOT,
                    bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=c, lw=STY.LW_EDGE, alpha=0.9))
            STY.panel_letter(ax, "abcdefghijkl"[i * 3 + j])
            if i == 0:
                ax.set_title(b, color=c, fontweight="bold")
            if j == 0:   # term of the row as the y label: it clears the tick labels by itself
                ax.set_ylabel(tlab, fontsize=STY.FS_LABEL, fontweight="bold", color="0.2")
            if i == nrow - 1:
                ax.set_xlabel("mean-state bias amplitude\n(residual | ACC)", labelpad=13)   # below the ×1e-n offset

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

    fig.subplots_adjust(left=0.13, right=0.99, top=0.965, bottom=0.115, wspace=0.08, hspace=0.22)
    # fidelity label left of the row labels: offset in points from the left column (fonts are in
    # points, so the gap survives STY.save's rescaling), centred on the column in figure fraction
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    off = max(ax.get_window_extent(r).x0 - ax.get_tightbbox(r).x0 for ax in axes[:, 0])
    off = off * 72 / fig.dpi + 4
    ymid = (axes[0, 0].get_position().y1 + axes[-1, 0].get_position().y0) / 2
    fig.text(0, ymid, f"{flab}  (residual | ACC)", rotation=90, va="center", ha="right",
             fontsize=STY.FS_LABEL,
             transform=mtransforms.blended_transform_factory(axes[0, 0].transAxes, fig.transFigure)
             + mtransforms.ScaledTranslation(-off / 72, 0, fig.dpi_scale_trans))
    # shared legend below, one row, no frame; improved items (filled/open as F7/F8)
    handles = ([Line2D([], [], marker="o", color="0.5", ls="", ms=np.sqrt(LSZ[l]), mew=STY.LW_EDGE,
                       label=f"lead {l}") for l in (1, 2, 3)] +
               [Line2D([], [], marker="o", mfc="0.35", mec="k", mew=STY.LW_EDGE, ls="", ms=5,
                       label="filled: robust mech (95% CI ∌ 0)"),
                Line2D([], [], marker="o", mfc="none", mec="0.35", mew=0.9, ls="", ms=5,
                       label="open: CI crosses 0"),
                Line2D([], [], color="0.3", ls="--", lw=0.9, label="partial fit | ACC")])
    fig.legend(handles=handles, fontsize=STY.FS_LEGEND, loc="lower center", ncol=len(handles),
               frameon=False, bbox_to_anchor=(0.5, 0.0), handletextpad=0.4, columnspacing=1.2)
    # no embedded title: the figure number lives only in the manuscript caption
    out = MP.figure_dir(args) / f"figS15_budget_{args.fidelity}.png"
    STY.save(fig, out, dpi=args.dpi)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
