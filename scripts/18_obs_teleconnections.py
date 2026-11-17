#!/usr/bin/env python
"""F2 (manuscript) — OBSERVED teleconnections (benchmark), one row per basin.

Per basin (PAC/ATL/MED): (1) homogeneous SST pattern (SST regressed on its own U); (2) precip
footprint (precip regressed on U = beacon); (3) series of the expansion coefficients U (SST) and
Z (precip; =V in the literature, renamed to avoid clashing with the wind V) of mode 1, with rUZ and
SCF annotated. Observation only (OISST/GPCC + MCA).

Usage:
    python scripts/18_obs_teleconnections.py
    python scripts/18_obs_teleconnections.py --detrend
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

from sahelsst import config as C
from sahelsst.analysis import screening as SC
from sahelsst.analysis import mca_teleconnection as MT
from sahelsst.core import masking as MK
from sahelsst.plotting import maps as MP
from sahelsst.plotting import style as STY

BASINS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}


def _obs_uv(cfg, basin, sst, pcp, detrend):
    d = MT._cell_fields(sst, pcp, cfg, basin, detrend=detrend)
    y, _ = MK.drop_nan_columns(d["y_box"].values)
    z, _ = MK.drop_nan_columns(d["z_box"].values)
    u, v = MT._uv_mode1(y, z, d["sidx"].values)
    yrs = np.asarray(d["years"])
    return yrs, u, v


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--detrend", action="store_true")
    MP.add_output_args(ap, STY.DPI)
    args = ap.parse_args()
    STY.apply()

    cfg = C.load_config()
    suffix = "_detrend" if args.detrend else ""
    mdir = C.data_dir("interim", cfg) / "mca"
    sst = SC.load_obs_sst(cfg); pcp = MT.load_obs_precip(cfg)
    foot = xr.open_dataset(mdir / f"mca_footprints{suffix}.nc").sel(mode=1)
    scal = {r["cell"]: r for r in csv.DictReader(open(mdir / f"mca_scalars{suffix}.csv"))
            if r["mode"] == "1"}
    sahel = cfg["regions"]["SAHEL"]["box"]
    sst_dom = cfg["regression_domains"]["sst"]
    pcp_dom = cfg["regression_domains"]["precip"]["box"]

    # SST extents CROPPED to the COMMON precip aspect -> same proportion, equal heights,
    # no distortion and NO gaps (SSTs are limited to their box; expanding would leave white)
    aspect = (pcp_dom[1] - pcp_dom[0]) / (pcp_dom[3] - pcp_dom[2])
    sst_ext = {b: MP.crop_aspect(sst_dom[b], aspect) for b in BASINS}
    VMAX_S, VMAX_P = 1.0, 0.8                       # colour ranges COMMON to the three basins

    fig = plt.figure(figsize=STY.size(STY.FULL_W, 100))
    gs = fig.add_gridspec(4, 3, width_ratios=[1, 1, 0.95],
                          height_ratios=[1, 1, 1, 0.06], hspace=0.16, wspace=0.12)

    m1 = m2 = None
    letters = "abcdefghi"
    for i, b in enumerate(BASINS):
        homog = xr.open_dataset(mdir / f"mca_sst_homog_{b}{suffix}.nc").sel(cell=f"obs_{b}", mode=1)
        sst_h = homog["sst_homog"]; sst_sig = homog["sst_homog_sig"]
        pcp_h = foot["precip_het"].sel(cell=f"obs_{b}")
        sc = scal[f"obs_{b}"]
        yrs, u, v = _obs_uv(cfg, b, sst, pcp, args.detrend)

        # (1) homogeneous SST — common range -1..1
        ax1 = fig.add_subplot(gs[i, 0], projection=MP.PROJ)
        m1 = MP.plot_field(ax1, sst_h, kind="sst", vmax=VMAX_S)
        MP.stipple(ax1, sst_sig, size=0.8, step=2)
        MP.region_box(ax1, cfg["regions"][b]["box"], ec=COL[b], lw=0.8, ls="--")
        MP.make_map_ax(ax1, extent=sst_ext[b], labels_bottom=(i == 2))
        MP.panel_label(ax1, letters[i * 3])
        ax1.text(-0.20, 0.5, b, transform=ax1.transAxes, rotation=90, va="center", ha="center",
                 color=COL[b], fontweight="bold", fontsize=STY.FS_LETTER)

        # (2) precip footprint — common range -0.8..0.8
        ax2 = fig.add_subplot(gs[i, 1], projection=MP.PROJ)
        m2 = MP.plot_field(ax2, pcp_h, kind="precip", vmax=VMAX_P)
        MP.region_box(ax2, sahel, ec="k", lw=0.7, ls="-")
        MP.make_map_ax(ax2, extent=pcp_dom, labels_bottom=(i == 2), labels_left=False)
        MP.panel_label(ax2, letters[i * 3 + 1])

        # (3) series U (SST) and Z (precip)
        ax3 = fig.add_subplot(gs[i, 2])
        ax3.axhline(0, color="0.7", lw=STY.LW_GRID)
        ax3.grid(axis="x", color="0.85", lw=STY.LW_GRID, zorder=0)
        ax3.plot(yrs, u, color=COL[b], lw=STY.LW_LINE, label="U (SST)")
        ax3.plot(yrs, v, color="0.35", lw=0.8, ls="--", label="Z (rainfall)")
        ax3.set_xlim(yrs.min(), yrs.max())
        lo, hi = ax3.get_ylim()                     # headroom: letter and stats box clear the curves
        yt = [t for t in ax3.get_yticks() if lo <= t <= hi]   # no ticks in the headroom
        ax3.set_ylim(lo, hi + 0.40 * (hi - lo))
        ax3.set_yticks(yt)
        MP.panel_label(ax3, letters[i * 3 + 2])
        ax3.text(0.98, 0.96, f"rUZ = {float(sc['r_uv']):+.2f}\nSCF = {100*float(sc['scf']):.0f}%",
                 transform=ax3.transAxes, va="top", ha="right", fontsize=STY.FS_ANNOT,
                 bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.7", lw=STY.LW_EDGE,
                           alpha=0.85))
        if i == 0:
            ax3.legend(fontsize=STY.FS_LEGEND, loc="upper center", bbox_to_anchor=(0.46, 1.0),
                       framealpha=0.9, handlelength=1.4, handletextpad=0.4)
        if i == 2:
            ax3.set_xlabel("year")
        ax3.tick_params(labelbottom=(i == 2))

    # HORIZONTAL colour bars, one per column, below the panels
    cax1 = fig.add_subplot(gs[3, 0]); cax2 = fig.add_subplot(gs[3, 1])
    for cax in (cax1, cax2):                        # lower the bars slightly
        p = cax.get_position(); cax.set_position([p.x0, p.y0 - 0.03, p.width, p.height])
    cb1 = fig.colorbar(m1, cax=cax1, orientation="horizontal", ticks=[-1, -0.5, 0, 0.5, 1])
    cb1.set_label("SST anomaly  (°C per σ of U)", fontsize=STY.FS_LABEL)
    cb1.ax.tick_params(labelsize=STY.FS_TICK, width=STY.LW_FRAME, length=2)
    cb1.outline.set_linewidth(STY.LW_FRAME)
    cb2 = fig.colorbar(m2, cax=cax2, orientation="horizontal", ticks=[-0.8, -0.4, 0, 0.4, 0.8])
    cb2.set_label("rainfall anomaly  (normalised, per σ of U)", fontsize=STY.FS_LABEL)
    cb2.ax.tick_params(labelsize=STY.FS_TICK, width=STY.LW_FRAME, length=2)
    cb2.outline.set_linewidth(STY.LW_FRAME)

    out = MP.figure_dir(args) / f"fig2_obs_teleconnections{suffix}.png"
    STY.save(fig, out, dpi=args.dpi)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
