#!/usr/bin/env python
"""F10 (manuscript) — closing the loop: mechanism fidelity governs RAINFALL SKILL.

Own figure of the closure (Results 3.7), two panels, no embedded number (the no. goes only in the
caption). Recomputes NOTHING: reads the products of `scripts/29_rain_skill_a2.py`.

  (a) scatter  fidelity → rainfall skill ACC(Z):  135 system×basin×lead cells coloured by
      basin; line per basin; box with partial r|ACC-SST and CI95 (basin + pooled).
  (b) unique-contribution bars  fid|sst  vs  sst|fid  (PAC/ATL/MED/POOLED) with CI95 — the
      collapse of pooled sst|fid (~0, CI crosses 0) must be read at first sight.

NOTATION: the RESPONSE expansion coefficient is **Z** (the literature usually denotes it V; here
Z so as not to confuse it with the wind V). acc_a2 = corr_t(Z_sys projected on the obs beacon,
Z_obs).

Data: data/interim/metrics/{acc_a2.csv, a2_skill_link.csv, mechanism.csv, mechanism_local.csv,
metrics.csv}.  Usage:  conda run -n sahelsst python scripts/30_rain_skill_closure.py
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from sahelsst import config as C
from sahelsst.plotting import maps as MP
from sahelsst.plotting import style as STY
from sahelsst.analysis import mechanism as ME

BAS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}
BMK = {"PAC": "o", "ATL": "s", "MED": "^"}
LSZ = {1: 30, 2: 18, 3: 10}                        # size = lead (+ large = - lag), as F6/F7/F9


def _free_corner_text(ax, txt, x, y, r_pt, margin_pt=3.0, max_raise=6):
    """Statistics box placed where it covers no marker (markers of radius `r_pt` points at data
    x, y). Candidates, in order: beside the panel letter (upper left), below it, upper right,
    lower right, lower left. If all are occupied the upper y limit is raised by 8 % of the
    range and the candidates are tried again (only empty space is added above the data)."""
    corners = [((0.12, 0.98), "top", "left"), ((0.02, 0.885), "top", "left"),
               ((0.98, 0.98), "top", "right"), ((0.98, 0.02), "bottom", "right"),
               ((0.02, 0.02), "bottom", "left")]
    fig = ax.figure
    for _ in range(max_raise + 1):
        fig.canvas.draw()
        rend = fig.canvas.get_renderer()
        k = fig.dpi / 72.0
        pts = ax.transData.transform(np.column_stack([x, y]))
        pad = (np.asarray(r_pt) + margin_pt) * k
        for (cx, cy), va, ha in corners:
            t = ax.text(cx, cy, txt, transform=ax.transAxes, va=va, ha=ha,
                        fontsize=STY.FS_ANNOT, zorder=6,
                        bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="0.6",
                                  lw=STY.LW_EDGE, alpha=.93))
            t.draw(rend)                       # sizes the bbox patch around the text
            bb = t.get_bbox_patch().get_window_extent(rend)
            hit = ((pts[:, 0] + pad > bb.x0) & (pts[:, 0] - pad < bb.x1) &
                   (pts[:, 1] + pad > bb.y0) & (pts[:, 1] - pad < bb.y1))
            if not hit.any():
                return t
            t.remove()
        lo, hi = ax.get_ylim()
        ax.set_ylim(lo, hi + 0.08 * (hi - lo))
    raise RuntimeError("no marker-free place for the statistics box")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--detrend", action="store_true",
                    help="S17: detrend replica of F10 (interannual closure; detrend-45 partition)")
    MP.add_output_args(ap, STY.DPI)
    args = ap.parse_args()
    STY.apply()
    sfx = "_detrend" if args.detrend else ""
    part = "detrend-45" if args.detrend else "primary-45"
    cfg = C.load_config()
    M = C.data_dir("interim", cfg) / "metrics"
    a2 = pd.read_csv(M / f"acc_a2{sfx}.csv")
    large = pd.read_csv(M / f"mechanism{sfx}.csv")[["system", "basin", "lead", "mech_congruence"]].rename(
        columns={"mech_congruence": "large"})
    local = pd.read_csv(M / f"mechanism_local{sfx}.csv")[["system", "basin", "lead", "mfc850_congr"]].rename(
        columns={"mfc850_congr": "local"})
    acc = pd.read_csv(M / f"metrics{sfx}.csv")[["system", "basin", "lead", "acc_index"]]
    fid = large.merge(local, on=["system", "basin", "lead"])
    fid["fidelity"] = fid[["large", "local"]].mean(axis=1)
    df = (a2.merge(fid[["system", "basin", "lead", "fidelity"]], on=["system", "basin", "lead"])
            .merge(acc, on=["system", "basin", "lead"]))
    # robust cell = whole 95% CI of the COMBINED fidelity above zero (ME.is_robust, as F6/F7)
    boot = pd.read_csv(M / f"mechanism_boot_combined{sfx}.csv")[["system", "basin", "lead", "mean_lo"]]
    df = df.merge(boot, on=["system", "basin", "lead"], how="left")
    df["robust"] = ME.is_robust(df["mean_lo"])
    ME.check_join(fid, {f"mechanism{sfx}": large, f"mechanism_local{sfx}": local},
                  label=f"30 large x local{sfx}")
    ME.check_join(df, {f"acc_a2{sfx}": a2, "fidelity": fid, f"metrics{sfx}": acc},
                  label=f"30 skill x fidelity x metrics{sfx}")
    ME.check_coverage(df, boot, label=f"30 robustness lookup{sfx}",
                      name=f"mechanism_boot_combined{sfx}")

    # dump: acc_a2 over the plotted cells, per basin and pooled (source of the numbers in the text)
    stats = []
    for b in BAS + ("POOLED",):
        d = df if b == "POOLED" else df[df.basin == b]
        lo, hi = d.loc[d.acc_a2.idxmin()], d.loc[d.acc_a2.idxmax()]
        label = lambda r: f"{r.system} {r.basin} L{int(r.lead)}"  # noqa: E731
        stats.append(dict(basin=b, n=len(d), n_systems=d.system.nunique(),
                          mean_acc_a2=d.acc_a2.mean(), median_acc_a2=d.acc_a2.median(),
                          min_acc_a2=lo.acc_a2, min_cell=label(lo),
                          max_acc_a2=hi.acc_a2, max_cell=label(hi),
                          n_acc_a2_gt_0=int((d.acc_a2 > 0).sum())))
    stats_path = M / f"fig9_stats{sfx}.csv"
    pd.DataFrame(stats).to_csv(stats_path, index=False, float_format="%.17g")
    print(f"OK -> {stats_path}")
    prim = (pd.read_csv(M / "a2_skill_link.csv")
              .query(f"metric=='a2' and partition=='{part}'").set_index("scope"))

    fig, (axS, axB) = plt.subplots(1, 2, figsize=STY.size(STY.FULL_W, 80),
                                   gridspec_kw=dict(width_ratios=[1.05, 1.0], wspace=0.22))
    fig.subplots_adjust(left=0.08, right=0.99, top=0.98, bottom=0.27)

    # (a) scatter fidelity -> rainfall skill (marker = basin, size = lead, F7/F9 style;
    #     fill = robust combined fidelity (CI95 ∌ 0) / open = crosses 0)
    axS.grid(True, color="0.88", lw=STY.LW_GRID); axS.set_axisbelow(True)
    axS.axhline(0, color="0.55", lw=0.5, zorder=1)
    for b in BAS:
        d = df[df.basin == b]
        rob = d.robust.values
        # robust = colour fill + dark edge; not robust = opaque WHITE fill + colour edge
        # (white, not "none": at this density a transparent centre shows what is below = dirty)
        axS.scatter(d.fidelity, d.acc_a2, marker=BMK[b], s=[LSZ[l] for l in d.lead],
                    facecolor=[COL[b] if r else "white" for r in rob],
                    edgecolors=["0.25" if r else COL[b] for r in rob],
                    linewidths=[STY.LW_EDGE if r else 0.9 for r in rob], alpha=0.9, zorder=3)
        sl, ic = np.polyfit(d.fidelity, d.acc_a2, 1)     # line through ALL (the partial-r universe)
        xx = np.linspace(d.fidelity.min(), d.fidelity.max(), 30)
        axS.plot(xx, sl * xx + ic, color=COL[b], lw=1.2, zorder=4)
    axS.set_xlabel("mechanism fidelity  (congruence)")
    axS.set_ylabel(r"rainfall skill   ACC($Z_\mathrm{sys}$, $Z_\mathrm{obs}$)")
    txt = "partial $r\\,|\\,$ACC$_\\mathrm{SST}$\n" + "\n".join(
        [rf"{b}: {prim.loc[b].r_part:+.2f} [{prim.loc[b].r_part_lo:+.2f}, {prim.loc[b].r_part_hi:+.2f}]"
         for b in BAS]
        + [rf"pool: {prim.loc['POOLED'].r_part:+.2f} "
           rf"[{prim.loc['POOLED'].r_part_lo:+.2f}, {prim.loc['POOLED'].r_part_hi:+.2f}]"])
    _free_corner_text(axS, txt, df.fidelity.values, df.acc_a2.values,
                      np.sqrt([LSZ[l] for l in df.lead]) / 2)
    STY.panel_letter(axS, "a")
    # legend BELOW panel (a), as F7/F8/F9: basin + lead + filled/open
    handles_a = ([Line2D([], [], marker=BMK[b], color=COL[b], ls="", ms=5, label=b) for b in BAS] +
                 [Line2D([], [], marker="o", color="0.5", ls="", ms=np.sqrt(LSZ[l]), mew=STY.LW_EDGE,
                         label=f"lead {l}") for l in (1, 2, 3)] +
                 [Line2D([], [], marker="o", mfc="0.35", mec="0.25", mew=STY.LW_EDGE, ls="", ms=5,
                         label="filled: robust fidelity (CI ∌ 0)"),
                  Line2D([], [], marker="o", mfc="white", mec="0.35", mew=0.9, ls="", ms=5,
                         label="open: CI crosses 0")])
    axS.legend(handles=handles_a, fontsize=STY.FS_LEGEND, loc="upper center",
               bbox_to_anchor=(0.5, -0.17), ncol=4, frameon=False, handletextpad=.3,
               columnspacing=0.9, labelspacing=.4)

    # (b) unique-contribution bars
    groups = ["PAC", "ATL", "MED", "POOLED"]
    xp = np.arange(len(groups)); w = 0.38

    def err(col):
        return ([prim.loc[g][col] - prim.loc[g][col + "_lo"] for g in groups],
                [prim.loc[g][col + "_hi"] - prim.loc[g][col] for g in groups])

    axB.grid(True, axis="y", color="0.88", lw=STY.LW_GRID); axB.set_axisbelow(True)
    axB.axhline(0, color="0.4", lw=0.5)
    axB.bar(xp - w / 2, [prim.loc[g].fid_g_sst for g in groups], w, yerr=err("fid_g_sst"),
            capsize=2, color="#2a7f62", ec="0.2", lw=STY.LW_EDGE, error_kw=dict(lw=0.7, capthick=0.7),
            label=r"fidelity $|$ ACC$_\mathrm{SST}$")
    axB.bar(xp + w / 2, [prim.loc[g].sst_g_fid for g in groups], w, yerr=err("sst_g_fid"),
            capsize=2, color="#c4c4c4", ec="0.2", lw=STY.LW_EDGE, error_kw=dict(lw=0.7, capthick=0.7),
            label=r"SST skill $|$ fidelity")
    axB.set_xticks(xp); axB.set_xticklabels(groups)
    axB.set_ylabel("unique partial $r$")
    # headroom above the tallest whisker so the panel letter does not sit on it
    ylo, yhi = axB.get_ylim()
    axB.set_ylim(ylo, yhi + 0.12 * (yhi - ylo))
    axB.legend(fontsize=STY.FS_LEGEND, loc="upper center", bbox_to_anchor=(0.5, -0.10), ncol=2,
               frameon=False, handletextpad=.4, columnspacing=1.4)
    # interpretation ("the predictor's unique contribution collapses to ~0") → caption / main text
    STY.panel_letter(axB, "b")

    # Z notation note → to the manuscript caption, not embedded in the figure
    fname = "figS17_rain_skill_detrend" if args.detrend else "fig10_rain_skill_closure"
    STY.save(fig, MP.figure_dir(args) / f"{fname}.png", dpi=args.dpi)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
