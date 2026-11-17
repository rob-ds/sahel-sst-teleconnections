#!/usr/bin/env python
"""F5 (manuscript) — teleconnections of the SYSTEMS (mirror of F2), one row per basin.

Replica of F2 for the C3S models (SST-skill gate-passers at lead `--lead`), one-model-one-vote
average (equal weight per system):
- (1) Homogeneous SST: composite (mean of systems); stippling = ≥12/16 systems with the regression
  locally significant (permutation+FDR) → inter-system AGREEMENT (not the obs test of F2).
- (2) precip footprint: multi-model composite (mean of systems).
- (3) expansion coef. U (SST), Z (precip; =V in the literature, renamed to avoid clashing with the
  wind V) of mode 1: one-model-one-vote mean + INTER-SYSTEM
  envelope (p10–p90). **Without the observed curve** (the obs benchmark is in F2); median rUZ
  and no. of systems annotated.

Same visual language as F2 (`scripts/18_…`): common colour ranges, shared horizontal colorbars,
panel letters, no embedded title. Requires `scripts/23_mca_expansion.py`.

Usage:
    python scripts/17_footprint.py            # lead 1 (representative)
    python scripts/17_footprint.py --lead 1 --detrend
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
from matplotlib.patches import Patch

from sahelsst import config as C
from sahelsst.analysis import metrics as M
from sahelsst.plotting import maps as MP
from sahelsst.plotting import style as STY

BASINS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}
STIPPLE_MIN_SYSTEMS = 12                            # stippling: significant in at least this many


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
    foot = xr.open_dataset(mdir / f"mca_footprints{suffix}.nc").sel(mode=1)["precip_het"]
    exp = xr.open_dataset(mdir / f"mca_expansion{suffix}.nc")
    cells = set(str(c) for c in exp["cell"].values)
    met = list(csv.DictReader(open(C.data_dir("interim", cfg) / "metrics" / f"metrics{suffix}.csv")))
    scal = {r["cell"]: r for r in csv.DictReader(open(mdir / f"mca_scalars{suffix}.csv"))
            if r["mode"] == "1"}                       # scf/rUZ per cell (mode 1)
    sahel = cfg["regions"]["SAHEL"]["box"]
    sst_dom = cfg["regression_domains"]["sst"]
    pcp_dom = cfg["regression_domains"]["precip"]["box"]

    # gate-passers per basin at the requested lead (SST-index skill)
    gate = {b: [r["system"] for r in met
                if r["basin"] == b and int(r["lead"]) == args.lead and r["acc_passes"] == "True"]
            for b in BASINS}

    # dump of the fidelity of the multi-model COMPOSITE vs obs (source of the ranges in the text).
    # Same core as the per-system fidelity (06_metrics.py): M.footprint_fidelity over the SAHEL
    # box with w = cos(lat)·|Rg_obs|. Covers the three leads, not only `--lead`.
    cdir = C.data_dir("interim", cfg) / "metrics"
    cdir.mkdir(parents=True, exist_ok=True)
    cpath = cdir / f"footprint_composite{suffix}.csv"
    with open(cpath, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["basin", "lead", "n_systems", "congruence", "pattern_corr"])
        for b in BASINS:
            for ld in (1, 2, 3):
                cl = [f"{r['system']}_{b}_lead{ld}" for r in met
                      if r["basin"] == b and int(r["lead"]) == ld and r["acc_passes"] == "True"]
                cl = [c for c in cl if c in cells]
                if not cl:
                    continue
                fid = M.footprint_fidelity(foot.sel(cell=f"obs_{b}"),
                                           foot.sel(cell=cl).mean("cell"), domain_box=sahel)
                w.writerow([b, ld, len(cl), repr(fid["congruence"]), repr(fid["pattern_corr"])])
    print(f"OK -> {cpath}")

    # SST extents cropped to the COMMON precip aspect (same as F2): equal heights, no gaps
    aspect = (pcp_dom[1] - pcp_dom[0]) / (pcp_dom[3] - pcp_dom[2])
    sst_ext = {b: MP.crop_aspect(sst_dom[b], aspect) for b in BASINS}
    VMAX_S, VMAX_P = 1.0, 0.8                       # ranges COMMON to the three basins (= F2)

    fig = plt.figure(figsize=STY.size(STY.FULL_W, 100))
    gs = fig.add_gridspec(4, 3, width_ratios=[1, 1, 0.95],
                          height_ratios=[1, 1, 1, 0.06], hspace=0.16, wspace=0.12)
    yrs = exp["year"].values
    m1 = m2 = None
    letters = "abcdefghi"
    for i, b in enumerate(BASINS):
        sysL = [s for s in gate[b] if f"{s}_{b}_lead{args.lead}" in cells]
        n = len(sysL)
        h_cells = [f"{s}_{b}_lead{args.lead}" for s in sysL]
        hds = xr.open_dataset(mdir / f"mca_sst_homog_{b}{suffix}.nc").sel(mode=1)
        sst_c = hds["sst_homog"].sel(cell=h_cells).mean("cell")     # one-model-one-vote
        sig_n = np.isfinite(hds["sst_homog_sig"].sel(cell=h_cells)).sum("cell")   # n signif.
        pcp_c = foot.sel(cell=h_cells).mean("cell")

        # (1) homogeneous SST — composite, common range −1..1
        ax1 = fig.add_subplot(gs[i, 0], projection=MP.PROJ)
        m1 = MP.plot_field(ax1, sst_c, kind="sst", vmax=VMAX_S)
        MP.stipple(ax1, sst_c.where(sig_n >= STIPPLE_MIN_SYSTEMS), size=0.8, step=2)   # agreement
        MP.region_box(ax1, cfg["regions"][b]["box"], ec=COL[b], lw=0.8, ls="--")
        MP.make_map_ax(ax1, extent=sst_ext[b], labels_bottom=(i == 2))
        MP.panel_label(ax1, letters[i * 3])
        ax1.text(-0.20, 0.5, b, transform=ax1.transAxes, rotation=90, va="center", ha="center",
                 color=COL[b], fontweight="bold", fontsize=STY.FS_LETTER)

        # (2) precip footprint — multi-model composite, common range −0.8..0.8
        ax2 = fig.add_subplot(gs[i, 1], projection=MP.PROJ)
        m2 = MP.plot_field(ax2, pcp_c, kind="precip", vmax=VMAX_P)
        MP.region_box(ax2, sahel, ec="k", lw=0.7, ls="-")
        MP.make_map_ax(ax2, extent=pcp_dom, labels_bottom=(i == 2), labels_left=False)
        MP.panel_label(ax2, letters[i * 3 + 1])

        # (3) series U, V: one-model-one-vote mean + p10–p90 envelope (NO obs)
        ax3 = fig.add_subplot(gs[i, 2])
        ax3.axhline(0, color="0.7", lw=STY.LW_GRID)
        ax3.grid(axis="x", color="0.85", lw=STY.LW_GRID, zorder=0)
        U = exp["u"].sel(cell=h_cells).values          # (system, year)
        V = exp["v"].sel(cell=h_cells).values
        ax3.fill_between(yrs, np.percentile(U, 10, 0), np.percentile(U, 90, 0),
                         color=COL[b], alpha=0.18, lw=0)
        ax3.fill_between(yrs, np.percentile(V, 10, 0), np.percentile(V, 90, 0),
                         color="0.5", alpha=0.16, lw=0)
        ax3.plot(yrs, U.mean(0), color=COL[b], lw=STY.LW_LINE, label="U (SST)")
        ax3.plot(yrs, V.mean(0), color="0.35", lw=0.8, ls="--", label="Z (rainfall)")
        ax3.set_xlim(yrs.min(), yrs.max())
        lo, hi = ax3.get_ylim()                     # headroom: letter and stats box clear the curves
        yt = [t for t in ax3.get_yticks() if lo <= t <= hi]   # no ticks in the headroom
        ax3.set_ylim(lo, hi + 0.55 * (hi - lo))
        ax3.set_yticks(yt)
        MP.panel_label(ax3, letters[i * 3 + 2])
        ruv = float(np.median([np.corrcoef(U[k], V[k])[0, 1] for k in range(n)]))
        scf = float(np.median([float(scal[c]["scf"]) for c in h_cells if c in scal]))
        ax3.text(0.98, 0.96, f"median rUZ = {ruv:+.2f}\nmedian SCF = {100*scf:.0f}%\n"
                 f"n = {n} systems", transform=ax3.transAxes, va="top", ha="right", fontsize=STY.FS_ANNOT,
                 bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.7", lw=STY.LW_EDGE,
                           alpha=0.85))
        if i == 2:
            ax3.set_xlabel("year")
            # SHARED legend outside, below panel (i); U in NEUTRAL colour (belongs to no basin)
            ax3.legend(handles=[
                Line2D([], [], color="0.25", lw=STY.LW_LINE, label="U (SST), system mean"),
                Line2D([], [], color="0.35", lw=0.8, ls="--", label="Z (rainfall), system mean"),
                Patch(fc="0.6", alpha=0.3, label="inter-system p10–p90")],
                fontsize=STY.FS_LEGEND, loc="upper center", bbox_to_anchor=(0.5, -0.30), ncol=1,
                framealpha=0.9)
        ax3.tick_params(labelbottom=(i == 2))

    # shared HORIZONTAL colour bars (same as F2)
    cax1 = fig.add_subplot(gs[3, 0]); cax2 = fig.add_subplot(gs[3, 1])
    for cax in (cax1, cax2):
        p = cax.get_position(); cax.set_position([p.x0, p.y0 - 0.03, p.width, p.height])
    cb1 = fig.colorbar(m1, cax=cax1, orientation="horizontal", ticks=[-1, -0.5, 0, 0.5, 1])
    cb1.set_label("SST anomaly  (°C per σ of U)", fontsize=STY.FS_LABEL)
    cb1.ax.tick_params(labelsize=STY.FS_TICK, width=STY.LW_FRAME, length=2)
    cb1.outline.set_linewidth(STY.LW_FRAME)
    cb2 = fig.colorbar(m2, cax=cax2, orientation="horizontal", ticks=[-0.8, -0.4, 0, 0.4, 0.8])
    cb2.set_label("rainfall anomaly  (normalised, per σ of U)", fontsize=STY.FS_LABEL)
    cb2.ax.tick_params(labelsize=STY.FS_TICK, width=STY.LW_FRAME, length=2)
    cb2.outline.set_linewidth(STY.LW_FRAME)

    out = MP.figure_dir(args) / f"fig5_system_teleconnections_L{args.lead}{suffix}.png"
    STY.save(fig, out, dpi=args.dpi)
    print("gate-passers: " +
          ", ".join(f"{b}={len(gate[b])}" for b in BASINS))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
