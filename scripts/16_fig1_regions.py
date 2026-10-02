#!/usr/bin/env python
"""S1 (suplementario) — regiones y diseño del análisis (figura de 3 paneles).

(a) Diseño MCA: las 3 cuencas SST (PAC/ATL/MED) y el predictando de precipitación (Sahel), con las
    vías de teleconexión documentadas como flechas que convergen en el Sahel (indicativas, NO skill).
(b) Dominios del MECANISMO por cuenca: de GRAN ESCALA (– –, el conducto SST→Sahel) y LOCAL (· ·,
    convergencia de flujo de humedad sobre el Sahel/corredor).
(c) Cubo de análisis (cuencas × leads × sistemas) y los dos ejes: proceso (SST → mecanismo → lluvia)
    y timing (lead 1→3).

Proyección Mercator acotada a la banda tropical (±40°) con land Natural Earth; a y b comparten el
MISMO dominio extendido [-180,180,-38,40]. Las CITAS de los mecanismos van al texto del manuscrito,
no a la figura. Solo dibuja cajas de `config.yaml`.

Uso:
    python scripts/16_fig1_regions.py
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

PROJ = ccrs.PlateCarree()
# Mercator acotada a la banda tropical (±40°): conforme, distorsión modesta a 40°, sin el
# aplastamiento de Equal Earth ni la rigidez de PlateCarree. Centro 0° -> Pacífico no se corta.
EXTENT = [-180, 180, -38, 50]
MAP = ccrs.Mercator(central_longitude=0, min_latitude=-42, max_latitude=54)
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}
SAHEL_C = "#2e7d32"
LAND = "#aeb9c0"; INK = "#1f2d3d"; GREY = "0.42"
HALO = [pe.withStroke(linewidth=3, foreground="white")]


def _plet(ax, lab):
    """Letra de panel en caja blanca (consistente con F1–F3)."""
    ax.text(0.012, 0.965, f"({lab})", transform=ax.transAxes, va="top", ha="left",
            fontsize=13, fontweight="bold", zorder=12,
            bbox=dict(boxstyle="square,pad=0.2", fc="white", ec="0.4", alpha=1.0))

ORDER = ("PAC", "ATL", "MED")
# nombre + palabra-clave del mecanismo (descriptivo; las citas van al texto)
INFO = {
    "PAC": ("Tropical Pacific", "Walker circulation (ENSO)"),
    "ATL": ("Tropical Atlantic", "Atlantic equatorial mode"),
    "MED": ("Mediterranean", "Mediterranean mode"),
}
RAD = {"PAC": 0.38, "ATL": 0.32, "MED": 0.26}   # curvatura de cada vía (+ = arquea al norte)


def _centroid(box):
    lon0, lon1, lat0, lat1 = box
    return (lon0 + lon1) / 2, (lat0 + lat1) / 2


def _basemap(ax, extent):
    ax.set_extent(extent, crs=PROJ)
    ax.add_feature(cfeature.LAND, facecolor=LAND, zorder=0)
    ax.add_feature(cfeature.BORDERS, edgecolor="white", linewidth=0.4, zorder=1)
    ax.add_feature(cfeature.COASTLINE, edgecolor="white", linewidth=0.5, zorder=1)
    ax.spines["geo"].set_visible(True)            # marco del panel (a/b encuadrados)
    ax.spines["geo"].set_edgecolor("0.3"); ax.spines["geo"].set_linewidth(1.0)


def _box(ax, box, ec, lw, ls):
    lon0, lon1, lat0, lat1 = box
    ax.add_patch(mpatches.Rectangle((lon0, lat0), lon1 - lon0, lat1 - lat0, fill=False,
                 edgecolor=ec, linewidth=lw, linestyle=ls, transform=PROJ, zorder=6))


def _badge(ax, lon, lat, n, color, s=360):
    """Marcador editorial: halo radial + círculo relleno con anillo blanco y número."""
    for ss, a in ((s * 5.0, 0.06), (s * 3.0, 0.10), (s * 1.6, 0.18)):
        ax.scatter(lon, lat, s=ss, c=color, alpha=a, edgecolors="none", transform=PROJ, zorder=4)
    ax.scatter(lon, lat, s=s, c=color, edgecolors="white", linewidths=1.6, transform=PROJ, zorder=5)
    ax.text(lon, lat, n, color="white", ha="center", va="center",
            fontsize=10, fontweight="bold", transform=PROJ, zorder=6)


def panel_a(ax, reg):
    """(a) cuencas SST + Sahel + vías de teleconexión."""
    sahel = reg["SAHEL"]["box"]; sx, sy = _centroid(sahel)
    _basemap(ax, EXTENT)
    for i, b in enumerate(ORDER, start=1):
        box = reg[b]["box"]
        ax.add_patch(mpatches.Rectangle((box[0], box[2]), box[1] - box[0], box[3] - box[2],
                     facecolor=COL[b], alpha=0.12, edgecolor=COL[b], linewidth=1.3,
                     transform=PROJ, zorder=2))
        cx, cy = _centroid(box)
        ax.add_patch(FancyArrowPatch((cx, cy), (sx, sy), transform=PROJ,
                     connectionstyle=f"arc3,rad={RAD[b]}", arrowstyle="-|>",
                     mutation_scale=14, lw=1.6, color=COL[b], alpha=0.55, zorder=3))
        _badge(ax, cx, cy, f"{i:02d}", COL[b])
    # Sahel: predictando (diana verde)
    for ss, a in ((1200, 0.10), (650, 0.20)):
        ax.scatter(sx, sy, s=ss, c=SAHEL_C, alpha=a, edgecolors="none", transform=PROJ, zorder=4)
    _box(ax, sahel, SAHEL_C, 1.8, "-")
    ax.scatter(sx, sy, s=110, marker="*", c="white", edgecolors=SAHEL_C, linewidths=1.0,
               transform=PROJ, zorder=6)
    ax.text(sahel[1] + 2, sy + 1.6, "SAHEL", color=SAHEL_C, ha="left", va="center", fontsize=10,
            fontweight="bold", transform=PROJ, zorder=7, path_effects=HALO)
    ax.text(sahel[1] + 2, sy - 2.4, "JAS rainfall · predictand", color=GREY, ha="left", va="center",
            fontsize=7.5, style="italic", transform=PROJ, zorder=7, path_effects=HALO)
    # leyenda numerada compacta (nombre + mecanismo; sin citas)
    handles = [Line2D([], [], marker="o", ls="", mfc=COL[b], mec="white", ms=9,
                      label=f"  {i:02d}  {INFO[b][0]} — {INFO[b][1]}")
               for i, b in enumerate(ORDER, start=1)]
    ax.legend(handles=handles, loc="lower left", fontsize=7.5, frameon=True, framealpha=0.92,
              handletextpad=0.2, borderpad=0.6, labelspacing=0.5)
    _plet(ax, "a")


def panel_b(ax, reg, gs_sec, lo_sec):
    """(b) dominios del mecanismo: gran escala (– –) y local (· ·)."""
    sahel = reg["SAHEL"]["box"]
    _basemap(ax, EXTENT)
    seen = []
    for b in ORDER:
        _box(ax, gs_sec[b]["box"], COL[b], 1.7, "--")   # gran escala (incl. pan-tropical PAC)
        lb = list(lo_sec[b]["box"])
        # PAC y ATL comparten el dominio LOCAL (mfc850, mismo box): anidar el coincidente con un
        # pequeño inset para que ambos punteados se vean (ver caption: dominio local PAC≡ATL).
        d = 2.0 * sum(1 for s in seen if s == tuple(lb))
        seen.append(tuple(lb))
        _box(ax, [lb[0] + d, lb[1] - d, lb[2] + d, lb[3] - d], COL[b], 1.5, ":")     # local (mfc850)
    _box(ax, sahel, SAHEL_C, 1.8, "-")
    leg = [mpatches.Patch(ec=COL[b], fc="none", label=INFO[b][0]) for b in ORDER] + \
          [Line2D([], [], color="0.3", ls="--", label="large-scale conduit"),
           Line2D([], [], color="0.3", ls=":", label="local moisture convergence"),
           Line2D([], [], color=SAHEL_C, ls="-", label="Sahel (target)")]
    ax.legend(handles=leg, fontsize=7, loc="lower left", bbox_to_anchor=(0.01, 0.13), ncol=2,
              framealpha=0.95, handlelength=1.7, columnspacing=1.0)   # subida sobre la línea roja −30°
    _plet(ax, "b")


def panel_c(ax):
    """(c) esquema del cubo de análisis."""
    ax.axis("off"); ax.set_xlim(0, 10); ax.set_ylim(0, 10)
    leads = (1, 2, 3)
    x0, y0, dx, dy = 1.9, 7.4, 1.7, 1.15
    for i, b in enumerate(ORDER):
        for j, ld in enumerate(leads):
            for d in (0.18, 0.09, 0.0):    # apilado -> "× N sistemas"
                ax.add_patch(mpatches.Rectangle((x0 + j * dx + d, y0 - i * dy + d), dx * 0.8,
                             dy * 0.7, fc="none" if d else COL[b], ec="0.3",
                             alpha=1.0 if d == 0 else 0.5, lw=0.8))
        ax.text(x0 - 0.25, y0 - i * dy + dy * 0.35, b, color=COL[b], ha="right", va="center",
                fontsize=11, fontweight="bold")
    for j, ld in enumerate(leads):
        ax.text(x0 + j * dx + dx * 0.4, y0 + 1.2, f"L{ld}", ha="center", fontsize=11)
    ax.text(x0 + 3 * dx + 0.2, y0 - dy, "× 16\nsystems", fontsize=9.5, color="0.3", va="center")
    ax.text(x0 + 1.5 * dx, y0 + 2.15, "analysis cube  (basins × leads × systems)", ha="center",
            fontsize=12, fontweight="bold")
    # eje de proceso (SST -> mecanismo -> lluvia)
    ax.annotate("", xy=(8.9, 3.9), xytext=(1.0, 3.9),
                arrowprops=dict(arrowstyle="-|>", color="0.2", lw=1.8))
    ax.text(5.0, 4.25, "process", ha="center", fontsize=10.5, style="italic", color="0.2")
    for x, t in ((1.4, "basin\nSST"), (5.0, "mechanism\n(large-scale + local)"),
                 (8.4, "Sahel\nrainfall")):
        ax.text(x, 3.45, t, ha="center", va="top", fontsize=10)
    # eje de timing (lead) — bien separado del bloque de proceso
    ax.annotate("", xy=(8.9, 0.7), xytext=(1.0, 0.7),
                arrowprops=dict(arrowstyle="-|>", color="0.3", lw=1.5))
    ax.text(5.0, 1.05, "timing: lead 1 → 2 → 3 (skill degradation)", ha="center", fontsize=10,
            style="italic", color="k")
    _plet(ax, "c")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    MP.add_output_args(ap, 300)
    args = ap.parse_args()
    cfg = C.load_config()
    reg = cfg["regions"]
    gs_sec = cfg["teleconnection_metrics"]["mechanism_sectors"]
    lo_sec = cfg["teleconnection_metrics"]["mechanism_sectors_local"]

    fig = plt.figure(figsize=(13, 13))
    gs = fig.add_gridspec(3, 1, height_ratios=[1.0, 1.0, 0.5], hspace=0.14)
    panel_a(fig.add_subplot(gs[0], projection=MAP), reg)
    panel_b(fig.add_subplot(gs[1], projection=MAP), reg, gs_sec, lo_sec)
    panel_c(fig.add_subplot(gs[2]))

    # sin título embebido: el número de figura va solo en el caption del manuscrito
    out = MP.figure_dir(args) / "figS1_regions.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=args.dpi, bbox_inches="tight")
    print(f"OK -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
