#!/usr/bin/env python
"""S1 (supplementary to F4) — SST skill screening: system × lead matrix per basin.

Per basin (panel), systems × lead matrix of the **SST-index ACC** (area mean of the box), with the
**field gate** marked: GREY cell = does NOT pass (field-significance < level). It is the INPUT
of the study (which systems have SST skill), separate from the fidelity result. Output figS1_.

Data: data/interim/screening/sst_screening{,_detrend}.csv (`04_screen_sst.py`).

Usage:
    python scripts/19_screening.py
    python scripts/19_screening.py --detrend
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

from sahelsst import config as C
from sahelsst.plotting import maps as MP
from sahelsst.plotting import style as STY
from sahelsst import systems as SY

BASINS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}
CMAP = "RdBu_r"; VMIN, VMAX = -1.0, 1.0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--detrend", action="store_true")
    MP.add_output_args(ap, STY.DPI)
    args = ap.parse_args()
    STY.apply()       # hatch.linewidth = LW_HATCH (thin diagonals of the ACC gate, as F6)

    cfg = C.load_config()
    suffix = "_detrend" if args.detrend else ""
    mdir = C.data_dir("interim", cfg) / "screening"
    rows = list(csv.DictReader(open(mdir / f"sst_screening{suffix}.csv")))
    cell = {(r["system"], r["basin"], int(r["lead"])): r for r in rows}
    # Table 1 names and Table 1 order (same helper as F6/S11-S12): internal ids never reach a
    # manuscript figure, and the row order matches every other system-by-row figure.
    systems = SY.order_systems({r["system"] for r in rows})
    labels = [SY.display_name(s) for s in systems]

    cmap = plt.get_cmap(CMAP).copy(); cmap.set_bad("0.9")
    norm = plt.Normalize(VMIN, VMAX)
    metrics = [("acc_index", "SST-index ACC"),
               ("msss_index", "SST-index MSSS (Murphy)")]
    fig, axes = plt.subplots(2, 3, figsize=STY.size(STY.FULL_W, 190),
                             gridspec_kw=dict(hspace=0.09, wspace=0.12))
    for mrow, (mkey, mlabel) in enumerate(metrics):
        for j, basin in enumerate(BASINS):
            ax = axes[mrow, j]
            Z = np.full((len(systems), 3), np.nan)
            for i, s in enumerate(systems):
                for k, ld in enumerate((1, 2, 3)):
                    r = cell.get((s, basin, ld))
                    if r:
                        Z[i, k] = float(r[mkey])
            ax.imshow(Z, cmap=cmap, norm=norm, aspect="auto")
            npass = 0
            for i, s in enumerate(systems):
                for k, ld in enumerate((1, 2, 3)):
                    r = cell.get((s, basin, ld))
                    if not r:
                        continue
                    passes = (r["passes"] == "True")
                    npass += passes
                    # visual language of F6: full colour ALWAYS + thin black edge
                    ax.add_patch(plt.Rectangle((k - .5, i - .5), 1, 1, fill=False,
                                               edgecolor="k", linewidth=STY.LW_EDGE, zorder=4))
                    if passes:                       # passes gate → triangular stamp ↗
                        t = 0.34
                        ax.add_patch(plt.Polygon([(k + .5 - t, i - .5), (k + .5, i - .5),
                                                  (k + .5, i - .5 + t)], closed=True,
                                                 facecolor="k", edgecolor="none", zorder=5))
                    else:                            # fails gate → diagonal hatch (keeps colour)
                        ax.add_patch(plt.Rectangle((k - .5, i - .5), 1, 1, fill=False, hatch="/////",
                                                   edgecolor="k", linewidth=0, zorder=3.5))
                    ax.text(k, i, f"{float(r[mkey]):+.2f}", ha="center", va="center",
                            fontsize=STY.FS_ANNOT, color="k", zorder=6)
            ax.set_xticks([0, 1, 2])
            ax.set_xticklabels(["L1", "L2", "L3"] if mrow == 1 else [""] * 3, fontsize=STY.FS_TICK)
            ax.set_yticks(range(len(systems)))
            ax.set_yticklabels(labels if j == 0 else [""] * len(systems), fontsize=STY.FS_TICK)
            ax.tick_params(length=0)
            if mrow == 0:
                # two lines, right-aligned: the panel letter sits at the upper left
                ax.set_title(f"{basin}\n{npass} pass SST skill test", fontsize=STY.FS_TITLE,
                             color=COL[basin], fontweight="bold", loc="right")
            ax.text(0.0, 1.015, f"({'abcdef'[mrow * 3 + j]})", transform=ax.transAxes,
                    va="bottom", ha="left", fontsize=STY.FS_LETTER, fontweight="bold")
        # metric label to the left of the row
        # (as a y label, so it sits clear of the system names whatever their width)
        axes[mrow, 0].set_ylabel(mlabel, fontsize=STY.FS_TITLE, fontweight="bold", labelpad=4)

    sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
    cb = fig.colorbar(sm, ax=axes, location="bottom", orientation="horizontal",
                      fraction=0.030, pad=0.05, shrink=0.45, aspect=40)
    cb.set_label("SST-index skill (ACC / MSSS; 1 = perfect, 0 = climatology)", size=STY.FS_LABEL)
    cb.ax.tick_params(labelsize=STY.FS_TICK, width=STY.LW_FRAME, length=2)
    cb.outline.set_linewidth(STY.LW_FRAME)
    # no embedded title: figure number, "grey = fails gate" and signal/detrend → to the caption
    out = MP.figure_dir(args) / f"figS1_screening{suffix}.png"
    STY.save(fig, out, dpi=args.dpi)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
