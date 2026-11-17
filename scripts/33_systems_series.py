#!/usr/bin/env python
"""S4 (supplementary to F5) — expansion series U,Z per SYSTEM: 16 systems × 3 basins matrix.

Third companion of `31_systems_sst.py` and `32_systems_precip.py` (S2, S3): one row per system, one column per basin, the
series of the expansion coef. U (SST) and Z (precip; =V in the literature, renamed to avoid clashing
with the wind V) of mode 1 of THAT system, with the **obs
overlaid** (black) as benchmark. Cells that **do not pass the SST skill gate** (at the lead) have
a grey background. Representative lead.

Usage:  conda run -n sahelsst python scripts/33_systems_series.py --lead 1
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import xarray as xr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from sahelsst import config as C
from sahelsst.plotting import maps as MP
from sahelsst.plotting import style as STY
from sahelsst import systems as SY
from sahelsst.analysis import screening as SC

BASINS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}
SNUM = {1: "S4", 2: "S7", 3: "S10"}    # no. of supplementary per lead (series)
# layout at final size (mm), as 31_systems_sst.py: two blocks of systems side by side (Table 1
# order runs down the left block, then down the right one), each block = 3 basin columns;
# system name above its row, rU/rZ above each panel
GAP_BLOCK, GAP_COL, GAP_ROW = 2.0, 3.2, 1.0
YLAB_W = 4.0                          # y tick labels left of each block
NAME_H, R_H, PANEL_H = 3.4, 3.0, 16.0  # name strip, rU/rZ strip, series panel
HEAD_H, XLAB_H, LEG_H = 4.2, 4.0, 6.0  # basin titles; x tick labels; legend
LW_SYS_U, LW_SYS_Z, LW_OBS_U, LW_OBS_Z = 0.9, 0.75, 0.7, 0.6


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--lead", type=int, default=1)
    ap.add_argument("--detrend", action="store_true")
    MP.add_output_args(ap, STY.DPI)
    args = ap.parse_args()
    STY.apply()

    cfg = C.load_config()
    suffix = "_detrend" if args.detrend else ""
    mdir = C.data_dir("interim", cfg) / "mca"
    exp = xr.open_dataset(mdir / f"mca_expansion{suffix}.nc")
    cells = set(str(c) for c in exp["cell"].values)
    yrs = exp["year"].values
    # Table 1 names and Table 1 order (same helper as F6/S11-S12): internal ids never
    # reach a manuscript figure, and the row order matches every other system-by-row figure.
    systems = SY.order_systems(SC.list_systems(cfg))
    met = list(csv.DictReader(open(C.data_dir("interim", cfg) / "metrics" / f"metrics{suffix}.csv")))
    passes = {(r["system"], r["basin"], int(r["lead"])): (r["acc_passes"] == "True") for r in met}

    n = len(systems)
    nblk = 2
    nrow = -(-n // nblk)                                   # rows per block
    W = STY.FULL_W / STY.MM                                # 160 mm
    nb = len(BASINS)
    pw = (W - 2 * YLAB_W - GAP_BLOCK - nblk * (nb - 1) * GAP_COL - 1.0) / (nblk * nb)
    pitch = NAME_H + R_H + PANEL_H + GAP_ROW
    Hmm = HEAD_H + nrow * pitch + XLAB_H + LEG_H
    fig = plt.figure(figsize=STY.size(STY.FULL_W, Hmm))

    def box(x, y, w, h):                                   # mm from the top-left -> fraction
        return [x / W, 1 - (y + h) / Hmm, w / W, h / Hmm]

    blk_w = YLAB_W + nb * pw + (nb - 1) * GAP_COL
    for k, s in enumerate(systems):
        bi, i = divmod(k, nrow)
        x0 = 0.5 + bi * (blk_w + GAP_BLOCK) + YLAB_W
        y0 = HEAD_H + i * pitch + NAME_H + R_H
        last = (i == nrow - 1) or (k == n - 1)
        for j, b in enumerate(BASINS):
            xj = x0 + j * (pw + GAP_COL)
            ax = fig.add_axes(box(xj, y0, pw, PANEL_H))
            cell = f"{s}_{b}_lead{args.lead}"
            gated = passes.get((s, b, args.lead), False)
            if not gated:
                ax.set_facecolor("0.92")                  # grey = does not pass gate
            ax.axhline(0, color="0.7", lw=STY.LW_GRID)
            uo = exp["u"].sel(cell=f"obs_{b}").values
            vo = exp["v"].sel(cell=f"obs_{b}").values
            # colour = source (basin = system, black = obs); style = variable (solid U, dashed Z)
            if cell in cells:
                us = exp["u"].sel(cell=cell).values
                vs = exp["v"].sel(cell=cell).values
                ax.plot(yrs, us, color=COL[b], lw=LW_SYS_U)
                ax.plot(yrs, vs, color=COL[b], lw=LW_SYS_Z, ls="--")
                # temporal system-obs fidelity: predictor (rU) and response (rZ), above the panel
                ru = float(np.corrcoef(us, uo)[0, 1])
                rv = float(np.corrcoef(vs, vo)[0, 1])
                fig.text((xj + pw) / W, 1 - (y0 - 0.4) / Hmm, f"rU {ru:+.2f}  rZ {rv:+.2f}",
                         va="bottom", ha="right", fontsize=STY.FS_ANNOT, color="0.15")
            ax.plot(yrs, uo, color="k", lw=LW_OBS_U)
            ax.plot(yrs, vo, color="k", lw=LW_OBS_Z, ls="--")
            ax.set_xlim(yrs.min(), yrs.max()); ax.set_ylim(-3, 3)
            ax.set_yticks([-2, 0, 2]); ax.set_xticks([1995, 2005, 2015])
            ax.tick_params(labelsize=STY.FS_TICK, labelbottom=last, labelleft=(j == 0))
            ax.grid(axis="x", color="0.9", lw=STY.LW_GRID)
            if i == 0:                                     # basin title above the first row
                fig.text((xj + pw / 2) / W, 1 - (HEAD_H - 0.8) / Hmm, b,
                         ha="center", va="bottom", color=COL[b], fontweight="bold",
                         fontsize=STY.FS_TITLE)
            if j == 0:                                     # system name above its row
                fig.text(xj / W, 1 - (y0 - R_H - 0.2) / Hmm, SY.display_name(s),
                         va="bottom", ha="left", fontsize=STY.FS_LABEL)

    # shared legend below
    # factorised legend: style = variable (solid/dashed), colour = source (basin/black)
    handles = [Line2D([], [], color="0.35", lw=1.2, ls="-", label="U (SST)"),
               Line2D([], [], color="0.35", lw=1.2, ls="--", label="Z (rainfall)"),
               Line2D([], [], color=COL["ATL"], lw=1.6, ls="-", label="system (basin colour)"),
               Line2D([], [], color="k", lw=1.4, ls="-", label="observed (black)"),
               plt.Rectangle((0, 0), 1, 1, fc="0.92", ec="0.6", lw=STY.LW_EDGE,
                             label="fails SST skill test")]
    fig.legend(handles=handles, loc="center", ncol=5, fontsize=STY.FS_LEGEND, frameon=False,
               bbox_to_anchor=(0.5, (LEG_H / 2) / Hmm), columnspacing=1.6)

    out = MP.figure_dir(args) / f"fig{SNUM[args.lead]}_systems_series_L{args.lead}{suffix}.png"
    STY.save(fig, out, dpi=args.dpi)
    print(f"OK -> {out}  ({n} systems × 3 basins, lead {args.lead})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
