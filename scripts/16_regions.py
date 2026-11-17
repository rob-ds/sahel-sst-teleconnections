#!/usr/bin/env python
"""F1 (manuscript) — regions and analysis design (3-panel figure).

(a) MCA design: the 3 SST basins (PAC/ATL/MED) and the precipitation predictand (Sahel), with the
    documented teleconnection pathways as arrows converging on the Sahel (indicative, NOT skill).
(b) MECHANISM domains per basin: LARGE-SCALE (– –, the SST→Sahel conduit) and LOCAL (· ·,
    moisture-flux convergence over the Sahel/corridor).
(c) Analysis cube (basins × leads × systems) and the two axes: process (SST → mechanism → rainfall)
    and timing (lead 1→3).

Mercator projection bounded to the tropical band (±40°) with Natural Earth land; a and b share the
SAME extended domain [-180,180,-38,40]. The mechanism CITATIONS go in the manuscript text,
not in the figure. Only draws boxes from `config.yaml`.

Usage:
    python scripts/16_regions.py
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import cartopy.crs as ccrs
import cartopy.feature as cfeature
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.patheffects as pe
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch

from sahelsst import config as C
from sahelsst.plotting import maps as MP
from sahelsst.plotting import style as STY

PROJ = ccrs.PlateCarree()
# Mercator bounded to the tropical band (±40°): conformal, modest distortion at 40°, without the
# flattening of Equal Earth or the rigidity of PlateCarree. Centre 0° -> Pacific is not cut.
EXTENT = [-180, 180, -38, 50]
MAP = ccrs.Mercator(central_longitude=0, min_latitude=-42, max_latitude=54)
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}
SAHEL_C = "#2e7d32"
LAND = "#aeb9c0"; INK = "#1f2d3d"; GREY = "0.42"
HALO = [pe.withStroke(linewidth=1.2, foreground="white")]


def _plet(ax, lab):
    """Panel letter in a white box (consistent with F2–F4)."""
    STY.panel_letter(ax, lab, x=0.012, y=0.965).set_zorder(12)

ORDER = ("PAC", "ATL", "MED")
# name + mechanism keyword (descriptive; citations go in the text)
INFO = {
    "PAC": ("Tropical Pacific", "Walker circulation (ENSO)"),
    "ATL": ("Tropical Atlantic", "Atlantic equatorial mode"),
    "MED": ("Mediterranean", "Mediterranean mode"),
}
RAD = {"PAC": 0.38, "ATL": 0.32, "MED": 0.26}   # curvature of each pathway (+ = bends north)


def _centroid(box):
    lon0, lon1, lat0, lat1 = box
    return (lon0 + lon1) / 2, (lat0 + lat1) / 2


def _basemap(ax, extent):
    ax.set_extent(extent, crs=PROJ)
    ax.add_feature(cfeature.LAND, facecolor=LAND, zorder=0)
    ax.add_feature(cfeature.BORDERS, edgecolor="white", linewidth=0.3, zorder=1)
    ax.add_feature(cfeature.COASTLINE, edgecolor="white", linewidth=STY.LW_COAST, zorder=1)
    ax.spines["geo"].set_visible(True)            # panel frame (a/b boxed)
    ax.spines["geo"].set_edgecolor("0.3"); ax.spines["geo"].set_linewidth(STY.LW_FRAME)


def _box(ax, box, ec, lw, ls):
    lon0, lon1, lat0, lat1 = box
    ax.add_patch(mpatches.Rectangle((lon0, lat0), lon1 - lon0, lat1 - lat0, fill=False,
                 edgecolor=ec, linewidth=lw, linestyle=ls, transform=PROJ, zorder=6))


def _badge(ax, lon, lat, n, color, s=95):
    """Editorial marker: radial halo + filled circle with white ring and number."""
    for ss, a in ((s * 5.0, 0.06), (s * 3.0, 0.10), (s * 1.6, 0.18)):
        ax.scatter(lon, lat, s=ss, c=color, alpha=a, edgecolors="none", transform=PROJ, zorder=4)
    ax.scatter(lon, lat, s=s, c=color, edgecolors="white", linewidths=0.8, transform=PROJ, zorder=5)
    ax.text(lon, lat, n, color="white", ha="center", va="center",
            fontsize=STY.FS_ANNOT, fontweight="bold", transform=PROJ, zorder=6)


def panel_a(ax, reg):
    """(a) SST basins + Sahel + teleconnection pathways."""
    sahel = reg["SAHEL"]["box"]; sx, sy = _centroid(sahel)
    _basemap(ax, EXTENT)
    for i, b in enumerate(ORDER, start=1):
        box = reg[b]["box"]
        ax.add_patch(mpatches.Rectangle((box[0], box[2]), box[1] - box[0], box[3] - box[2],
                     facecolor=COL[b], alpha=0.12, edgecolor=COL[b], linewidth=0.8,
                     transform=PROJ, zorder=2))
        cx, cy = _centroid(box)
        ax.add_patch(FancyArrowPatch((cx, cy), (sx, sy), transform=PROJ,
                     connectionstyle=f"arc3,rad={RAD[b]}", arrowstyle="-|>",
                     mutation_scale=8, lw=0.9, color=COL[b], alpha=0.55, zorder=3))
        _badge(ax, cx, cy, f"{i:02d}", COL[b])
    # Sahel: predictand (green target)
    for ss, a in ((300, 0.10), (160, 0.20)):
        ax.scatter(sx, sy, s=ss, c=SAHEL_C, alpha=a, edgecolors="none", transform=PROJ, zorder=4)
    _box(ax, sahel, SAHEL_C, 1.0, "-")
    ax.scatter(sx, sy, s=30, marker="*", c="white", edgecolors=SAHEL_C, linewidths=0.5,
               transform=PROJ, zorder=6)
    ax.text(sahel[1] + 2, sy + 3.0, "SAHEL", color=SAHEL_C, ha="left", va="center", fontsize=STY.FS_LABEL,
            fontweight="bold", transform=PROJ, zorder=7, path_effects=HALO)
    ax.text(sahel[1] + 2, sy - 3.4, "JAS rainfall · predictand", color=GREY, ha="left", va="center",
            fontsize=STY.FS_ANNOT, style="italic", transform=PROJ, zorder=7, path_effects=HALO)
    # compact numbered legend (name + mechanism; no citations)
    handles = [Line2D([], [], marker="o", ls="", mfc=COL[b], mec="white", ms=5, mew=STY.LW_EDGE,
                      label=f"  {i:02d}  {INFO[b][0]} — {INFO[b][1]}")
               for i, b in enumerate(ORDER, start=1)]
    ax.legend(handles=handles, loc="lower left", fontsize=STY.FS_LEGEND, frameon=True, framealpha=0.92,
              handletextpad=0.2, borderpad=0.4, labelspacing=0.3, edgecolor="0.8").get_frame().set_linewidth(STY.LW_EDGE)
    _plet(ax, "a")


def panel_b(ax, reg, gs_sec, lo_sec):
    """(b) mechanism domains: large-scale (– –) and local (· ·)."""
    sahel = reg["SAHEL"]["box"]
    _basemap(ax, EXTENT)
    seen = []
    for b in ORDER:
        _box(ax, gs_sec[b]["box"], COL[b], 1.0, "--")   # large-scale (incl. pan-tropical PAC)
        lb = list(lo_sec[b]["box"])
        # PAC and ATL share the LOCAL domain (mfc850, same box): nest the coincident one with a
        # small inset so that both dotted boxes show (see caption: local domain PAC≡ATL).
        d = 2.0 * sum(1 for s in seen if s == tuple(lb))
        seen.append(tuple(lb))
        _box(ax, [lb[0] + d, lb[1] - d, lb[2] + d, lb[3] - d], COL[b], 1.0, ":")     # local (mfc850)
    _box(ax, sahel, SAHEL_C, 1.0, "-")
    leg = [mpatches.Patch(ec=COL[b], fc="none", label=INFO[b][0]) for b in ORDER] + \
          [Line2D([], [], color="0.3", ls="--", lw=1.0, label="large-scale conduit"),
           Line2D([], [], color="0.3", ls=":", lw=1.0, label="local moisture convergence"),
           Line2D([], [], color=SAHEL_C, ls="-", lw=1.0, label="Sahel (target)")]
    ax.legend(handles=leg, fontsize=STY.FS_LEGEND, loc="lower left", bbox_to_anchor=(0.01, 0.13), ncol=2,
              frameon=True, framealpha=0.95, edgecolor="0.8", handlelength=1.7, columnspacing=1.0,
              borderpad=0.4, labelspacing=0.3).get_frame().set_linewidth(STY.LW_EDGE)   # above the −30° red line
    _plet(ax, "b")


def panel_c(ax):
    """(c) sketch of the analysis cube."""
    ax.axis("off"); ax.set_xlim(0, 10); ax.set_ylim(0, 10)
    leads = (1, 2, 3)
    x0, y0, dx, dy = 1.9, 7.4, 1.7, 1.15
    for i, b in enumerate(ORDER):
        for j, ld in enumerate(leads):
            for d in (0.18, 0.09, 0.0):    # stacked -> "× N systems"
                ax.add_patch(mpatches.Rectangle((x0 + j * dx + d, y0 - i * dy + d), dx * 0.8,
                             dy * 0.7, fc="none" if d else COL[b], ec="0.3",
                             alpha=1.0 if d == 0 else 0.5, lw=STY.LW_EDGE))
        ax.text(x0 - 0.25, y0 - i * dy + dy * 0.35, b, color=COL[b], ha="right", va="center",
                fontsize=STY.FS_TITLE, fontweight="bold")
    for j, ld in enumerate(leads):
        ax.text(x0 + j * dx + dx * 0.4, y0 + 1.2, f"L{ld}", ha="center", fontsize=STY.FS_LABEL)
    ax.text(x0 + 3 * dx + 0.2, y0 - dy, "× 16\nsystems", fontsize=STY.FS_ANNOT, color="0.3", va="center")
    ax.text(x0 + 1.5 * dx, y0 + 2.15, "analysis cube  (basins × leads × systems)", ha="center",
            fontsize=STY.FS_TITLE, fontweight="bold")
    # process axis (SST -> mechanism -> rainfall)
    ax.annotate("", xy=(8.9, 3.9), xytext=(1.0, 3.9),
                arrowprops=dict(arrowstyle="-|>", color="0.2", lw=0.9))
    ax.text(5.0, 4.25, "process", ha="center", fontsize=STY.FS_LABEL, style="italic", color="0.2")
    for x, t in ((1.4, "basin\nSST"), (5.0, "mechanism\n(large-scale + local)"),
                 (8.4, "Sahel\nrainfall")):
        ax.text(x, 3.45, t, ha="center", va="top", fontsize=STY.FS_LABEL)
    # timing axis (lead) — well separated from the process block
    ax.annotate("", xy=(8.9, 0.7), xytext=(1.0, 0.7),
                arrowprops=dict(arrowstyle="-|>", color="0.3", lw=0.9))
    ax.text(5.0, 1.05, "timing: lead 1 → 2 → 3 (skill degradation)", ha="center", fontsize=STY.FS_LABEL,
            style="italic", color="k")
    _plet(ax, "c")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    MP.add_output_args(ap, STY.DPI)
    args = ap.parse_args()
    STY.apply()
    cfg = C.load_config()
    reg = cfg["regions"]
    gs_sec = cfg["teleconnection_metrics"]["mechanism_sectors"]
    lo_sec = cfg["teleconnection_metrics"]["mechanism_sectors_local"]

    fig = plt.figure(figsize=STY.size(STY.FULL_W, 148))
    gs = fig.add_gridspec(3, 1, height_ratios=[1.0, 1.0, 1.05], hspace=0.06,
                          left=0.01, right=0.99, top=0.99, bottom=0.01)
    panel_a(fig.add_subplot(gs[0], projection=MAP), reg)
    panel_b(fig.add_subplot(gs[1], projection=MAP), reg, gs_sec, lo_sec)
    panel_c(fig.add_subplot(gs[2]))

    # no embedded title: the figure number goes only in the manuscript caption
    out = MP.figure_dir(args) / "fig1_regions.png"
    STY.save(fig, out, dpi=args.dpi)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
