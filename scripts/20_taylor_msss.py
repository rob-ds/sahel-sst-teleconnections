#!/usr/bin/env python
"""F4 — SST Taylor with integrated MSSS (iso-contours) per basin.

Recomputes the SST index (area mean of the box) per (system, basin, lead) and obs; a single
`sst_skill.msss` call yields correlation R and σ-ratio a (Taylor coords) and the Murphy MSSS. The
**MSSS is integrated as iso-contours** in the Taylor, because MSSS_centred = 2·a·R − a² is a
function of (R, a) (MSSS ceiling = R² at a = R).
Each point = system×lead (size = lead; filled = passes gate,
open = not). ★ = obs (R=1, a=1). A single figure gathers correlation, amplitude, RMSE (distance),
MSSS and gate.

Usage:
    python scripts/20_taylor_msss.py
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
from sahelsst.analysis import screening as SC
from sahelsst.analysis import sst_skill as S
from sahelsst.preprocess import pipeline as P

BASINS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}
BMK = {"PAC": "o", "ATL": "s", "MED": "^"}        # marker = basin (consistent with F6/F7/F8)
LEADS = (1, 2, 3)
SZ = {1: 26, 2: 15, 3: 8}      # size = lead (convention: + large = - lag)


def _decomp(cfg, basin, system, lead, o_idx):
    spec = SC.basin_spec(cfg, basin)
    h = SC.crop_basin(SC.load_sst(system, lead, cfg), spec)
    h_idx = P.region_mean(h, spec["box"], spec.get("excludes"))
    hi, oi = xr.align(h_idx, o_idx, join="inner")
    return S.msss(hi.values, oi.values)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--detrend", action="store_true")
    MP.add_output_args(ap, STY.DPI)
    args = ap.parse_args()
    STY.apply()
    cfg = C.load_config()
    suffix = "_detrend" if args.detrend else ""
    systems = SC.list_systems(cfg)
    gate = {(r["system"], r["basin"], int(r["lead"])): (r["passes"] == "True")
            for r in csv.DictReader(open(
                C.data_dir("interim", cfg) / "screening" / f"sst_screening{suffix}.csv"))}

    D = {b: {} for b in BASINS}
    for b in BASINS:
        spec = SC.basin_spec(cfg, b)
        o = SC.crop_basin(SC.load_obs_sst(cfg), spec)
        o_idx = P.region_mean(o, spec["box"], spec.get("excludes"))
        for s in systems:
            for ld in LEADS:
                try:
                    D[b][(s, ld)] = _decomp(cfg, b, s, ld, o_idx)
                except Exception as e:
                    print(f"  [skip] {s} {b} L{ld}: {e}")

    # dump of the Taylor coordinates (cross-check vs acc_index of sst_screening.csv)
    tp = C.data_dir("interim", cfg) / "screening" / f"taylor_points{suffix}.csv"
    tp.parent.mkdir(parents=True, exist_ok=True)
    with open(tp, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["basin", "system", "lead", "correlation", "sigma_ratio"])
        for b in BASINS:
            for (s, ld), d in D[b].items():
                w.writerow([b, s, ld, repr(float(d.correlation)), repr(float(d.sigma_ratio))])
    print(f"OK -> {tp}")

    rmax = 1.65
    TH = np.linspace(0, np.pi / 2, 120); RR = np.linspace(0.001, rmax, 120)
    TG, RG = np.meshgrid(TH, RR)
    MS = 2 * RG * np.cos(TG) - RG ** 2          # centred MSSS = 2aR - a^2 (colour shading)
    RMSE = np.sqrt(RG ** 2 + 1 - 2 * RG * np.cos(TG))   # normalised RMSE (arcs centred on obs)

    fig = plt.figure(figsize=STY.size(STY.FULL_W, 62))
    cs = None
    for j, b in enumerate(BASINS):
        ax = fig.add_subplot(1, 3, j + 1, projection="polar")
        ax.set_thetamin(0); ax.set_thetamax(90)
        ax.set_theta_zero_location("E"); ax.set_theta_direction(1)
        ax.set_rlim(0, rmax)
        ax.set_yticks(np.arange(0, 1.61, 0.2))   # σ-ratio ticks as in the larger rendering
        ax.set_xticks([])                        # remove the degree ticks/lines (0–90°)
        ax.tick_params(axis="y", labelsize=STY.FS_TICK, pad=3)   # σ-ratio (radial): + large and separated
        ax.yaxis.grid(True, color="0.55", linewidth=STY.LW_GRID, alpha=0.9)   # darker σ circles
        # MSSS as colour shading (background)
        cs = ax.contourf(TG, RG, MS, levels=np.linspace(-0.4, 1.0, 15), cmap="BrBG", alpha=0.45,
                         zorder=0, extend="min")
        # contours = RMSE (arcs centred on ★ obs)
        cl = ax.contour(TG, RG, RMSE, levels=[0.25, 0.5, 0.75, 1.0, 1.25, 1.5], colors="0.35",
                        linewidths=0.4, zorder=1)
        # label positions pinned on each arc (angle seen from ★ obs), so that no arc loses its label
        phi = {0.25: 90, 0.5: 135, 0.75: 145, 1.0: 128, 1.25: 105, 1.5: 116}
        xy = [(1 + d * np.cos(np.deg2rad(f)), d * np.sin(np.deg2rad(f))) for d, f in phi.items()]
        ax.clabel(cl, fontsize=STY.FS_ANNOT, fmt="RMSE=%.2f", inline_spacing=2,
                  manual=[(np.arctan2(y, x), np.hypot(x, y)) for x, y in xy])
        # correlation grid (radii at constant R): faint lines, values in BLACK
        for R in (0.2, 0.4, 0.6, 0.8, 0.9, 0.95):
            th = np.arccos(R)
            ax.plot([th, th], [0, rmax], color="0.55", lw=STY.LW_GRID, zorder=0.5)
            ax.text(th, rmax * 1.06, f"{R}", fontsize=STY.FS_TICK, color="k", ha="center", va="center")
        ax.plot(0, 1.0, marker="*", color="k", ms=8, zorder=6, clip_on=False)   # ★ obs (full)
        for (s, ld), d in D[b].items():
            R = float(np.clip(d.correlation, 0, 1)); a = float(d.sigma_ratio)
            passes = gate.get((s, b, ld), False)
            ax.scatter(np.arccos(R), a, s=SZ[ld], marker=BMK[b],
                       facecolor=COL[b] if passes else "none",
                       edgecolor="0.25" if passes else COL[b],
                       linewidths=STY.LW_EDGE if passes else 0.8, alpha=0.85, zorder=4)
        ax.set_title(b, color=COL[b], fontweight="bold", pad=10)
        ax.text(np.deg2rad(45), rmax * 1.13, "correlation", fontsize=STY.FS_LABEL, color="k",
                ha="center", va="center", rotation=-45)
        ax.set_xlabel("σ model / σ obs", labelpad=14)
        STY.panel_letter(ax, "abc"[j], x=0.02, y=0.97)

    fig.subplots_adjust(wspace=0.32)
    cbar = fig.colorbar(cs, ax=fig.get_axes(), location="right", fraction=0.026, pad=0.02,
                        shrink=0.9, extend="min")
    cbar.set_label("MSSS (centred)"); cbar.ax.tick_params(labelsize=STY.FS_TICK)
    cbar.outline.set_linewidth(STY.LW_FRAME)
    leg = ([Line2D([], [], marker=BMK[b], color=COL[b], ls="", ms=4.5, label=b) for b in BASINS] +
           [Line2D([], [], marker="o", color="0.4", ls="", ms=np.sqrt(SZ[l]),
                   label=f"lead {l}") for l in LEADS] +
           [Line2D([], [], marker="o", mfc="0.4", mec="0.25", mew=STY.LW_EDGE, ls="", ms=4.5, label="passes SST skill test"),
            Line2D([], [], marker="o", mfc="none", mec="0.4", mew=0.8, ls="", ms=4.5, label="fails SST skill test"),
            Line2D([], [], marker="*", color="k", ls="", ms=7, label="obs")])
    fig.legend(handles=leg, fontsize=STY.FS_LEGEND, loc="lower center", ncol=9, frameon=False,
               columnspacing=1.0, handletextpad=0.3, bbox_to_anchor=(0.5, 0.0))
    # method note (shading=MSSS, arcs=RMSE, angle=correlation, radius=σ-ratio) → goes to the CAPTION
    out = MP.figure_dir(args) / f"fig4_taylor_msss{suffix}.png"
    STY.save(fig, out, dpi=args.dpi)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
