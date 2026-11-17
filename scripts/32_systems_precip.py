#!/usr/bin/env python
"""S3 (supplementary to F5) — PRECIP footprint per SYSTEM: 16 systems × 3 basins matrix (lead).

Companion of `31_systems_sst.py` (S2): one row per system, one column per basin, individual
precip footprint (precip regressed on the system's U), at the representative lead. **No stippling**
(consistent with F2/F5: footprint significance is at the mode/pattern level —SCF/rUV, congruence/
bootstrap—, not point by point; at n=24 the derivative is noisy). Colour range common to
F2/F5 (±0.8).

Usage:  conda run -n sahelsst python scripts/32_systems_precip.py --lead 1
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
SNUM = {1: "S3", 2: "S6", 3: "S9"}    # no. of supplementary per lead (precip)
# layout at final size (mm), same geometry as 31_systems_sst.py: two blocks of systems side by
# side (Table 1 order runs down the left block, then down the right one), each block = 3 basin
# columns; system name above its row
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
    sahel = cfg["regions"]["SAHEL"]["box"]
    pcp_dom = cfg["regression_domains"]["precip"]["box"]
    VMAX = 0.8
    foot = xr.open_dataset(mdir / f"mca_footprints{suffix}.nc").sel(mode=1)["precip_het"]

    n = len(systems)
    nblk = 2
    nrow = -(-n // nblk)                                   # rows per block
    aspect = (pcp_dom[1] - pcp_dom[0]) / (pcp_dom[3] - pcp_dom[2])     # = 2.0 (same as S2)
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
            m = MP.plot_field(ax, foot.sel(cell=cell), kind="precip", vmax=VMAX)
            MP.region_box(ax, sahel, ec="k", lw=0.6, ls="-")
            MP.make_map_ax(ax, extent=pcp_dom, gridlines=False)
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
    cb = fig.colorbar(m, cax=cax, orientation="horizontal", ticks=[-0.8, -0.4, 0, 0.4, 0.8])
    cb.set_label("rainfall anomaly  (normalised, per σ of U);  black box = Sahel target",
                 fontsize=STY.FS_LABEL)
    cb.ax.tick_params(labelsize=STY.FS_TICK, width=STY.LW_FRAME, length=2)
    cb.outline.set_linewidth(STY.LW_FRAME)

    out = MP.figure_dir(args) / f"fig{SNUM[args.lead]}_systems_precip_L{args.lead}{suffix}.png"
    STY.save(fig, out, dpi=args.dpi)
    print(f"OK -> {out}  ({n} systems × 3 basins, lead {args.lead})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
