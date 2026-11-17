#!/usr/bin/env python
"""S2 (supplementary to F5) — homogeneous SST per SYSTEM: 16 systems × 3 basins (lead `--lead`).

Overview of the INDIVIDUAL homogeneous SST patterns (not composite): one row per system,
one column per basin, at the representative lead. **Stippling = each system's own significance**
(permutation+FDR; here the pointwise test does apply, it is a single field per system, not a
composite). Colour range common to F2/F5 (±1). Small maps = pattern overview;
obs benchmark is in F2.

Usage:  conda run -n sahelsst python scripts/31_systems_sst.py --lead 1
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import xarray as xr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from sahelsst import config as C
from sahelsst import systems as SY
from sahelsst.analysis import screening as SC
from sahelsst.plotting import maps as MP
from sahelsst.plotting import style as STY

BASINS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}
SNUM = {1: "S2", 2: "S5", 3: "S8"}     # no. of supplementary per lead (SST)
# layout at final size (mm): two blocks of systems side by side (Table 1 order runs down the
# left block, then down the right one), each block = 3 basin columns; system name above its row
GAP_BLOCK, GAP_COL, GAP_ROW = 4.0, 1.2, 1.0
NAME_H, HEAD_H = 3.6, 4.0              # name strip above each row; basin titles on top
CB_H, CB_FOOT = 2.4, 9.5              # colorbar bar; its ticks and label below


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
    # Table 1 names and Table 1 order (same helper as F6/S11-S12): internal ids never
    # reach a manuscript figure, and the row order matches every other system-by-row figure.
    systems = SY.order_systems(SC.list_systems(cfg))
    sst_dom = cfg["regression_domains"]["sst"]
    pcp_dom = cfg["regression_domains"]["precip"]["box"]
    aspect = (pcp_dom[1] - pcp_dom[0]) / (pcp_dom[3] - pcp_dom[2])     # = 2.0 (same as F2/F5)
    ext = {b: MP.crop_aspect(sst_dom[b], aspect) for b in BASINS}
    VMAX = 1.0
    H = {b: xr.open_dataset(mdir / f"mca_sst_homog_{b}{suffix}.nc").sel(mode=1) for b in BASINS}

    n = len(systems)
    nblk = 2
    nrow = -(-n // nblk)                                   # rows per block
    W = STY.FULL_W / STY.MM                                # 160 mm
    mw = (W - 1.0 - GAP_BLOCK - nblk * (len(BASINS) - 1) * GAP_COL) / (nblk * len(BASINS))
    mh = mw / aspect                                       # map box with the extent's aspect
    pitch = NAME_H + mh + GAP_ROW
    Hmm = HEAD_H + nrow * pitch + 2.0 + CB_H + CB_FOOT
    fig = plt.figure(figsize=STY.size(STY.FULL_W, Hmm))

    def box(x, y, w, h):                                   # mm from the top-left -> fraction
        return [x / W, 1 - (y + h) / Hmm, w / W, h / Hmm]

    blk_w = len(BASINS) * mw + (len(BASINS) - 1) * GAP_COL
    m = None
    for k, s in enumerate(systems):
        bi, i = divmod(k, nrow)
        x0 = 0.5 + bi * (blk_w + GAP_BLOCK)
        y0 = HEAD_H + i * pitch + NAME_H
        for j, b in enumerate(BASINS):
            ax = fig.add_axes(box(x0 + j * (mw + GAP_COL), y0, mw, mh), projection=MP.PROJ)
            cell = f"{s}_{b}_lead{args.lead}"
            m = MP.plot_field(ax, H[b]["sst_homog"].sel(cell=cell), kind="sst", vmax=VMAX)
            MP.stipple(ax, H[b]["sst_homog_sig"].sel(cell=cell), size=0.6, step=3)
            MP.region_box(ax, cfg["regions"][b]["box"], ec=COL[b], lw=0.6, ls="--")
            MP.make_map_ax(ax, extent=ext[b], gridlines=False)
            if i == 0:                                     # basin title above the name strip
                fig.text((x0 + j * (mw + GAP_COL) + mw / 2) / W, 1 - (HEAD_H - 0.8) / Hmm, b,
                         ha="center", va="bottom", color=COL[b], fontweight="bold",
                         fontsize=STY.FS_TITLE)
            if j == 0:
                ax.text(0.0, 1.0, SY.display_name(s), transform=ax.transAxes,
                        va="bottom", ha="left", fontsize=STY.FS_LABEL)
                ax.texts[-1].set_y(1.0 + 0.6 / mh)        # 0.6 mm above the map frame

    cb_w = 0.5 * W
    cax = fig.add_axes(box((W - cb_w) / 2, HEAD_H + nrow * pitch + 2.0, cb_w, CB_H))
    cb = fig.colorbar(m, cax=cax, orientation="horizontal", ticks=[-1, -0.5, 0, 0.5, 1])
    cb.set_label("SST anomaly  (°C per σ of U);  stippling: per-system significance (perm.+FDR)",
                 fontsize=STY.FS_LABEL)
    cb.ax.tick_params(labelsize=STY.FS_TICK, width=STY.LW_FRAME, length=2)
    cb.outline.set_linewidth(STY.LW_FRAME)

    out = MP.figure_dir(args) / f"fig{SNUM[args.lead]}_systems_sst_L{args.lead}{suffix}.png"
    STY.save(fig, out, dpi=args.dpi)
    print(f"OK -> {out}  ({n} systems × 3 basins, lead {args.lead})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
