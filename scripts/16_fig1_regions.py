#!/usr/bin/env python
"""F1 (manuscrito) — regiones y diseño del análisis.

(A) Mundo: las 3 cuencas SST (PAC/ATL/MED) + el predictando de precip (Sahel) = el diseño MCA.
(B) África Occidental: los dominios del MECANISMO por cuenca — gran escala (dashed) y local (dotted).
(C) Esquema del cubo de análisis (sistemas × cuencas × leads) y los dos ejes: proceso (SST →
    mecanismo → lluvia) y timing (lead 1→3).

Solo dibuja cajas de `config.yaml` (sin cómputo). Uso:
    python scripts/16_fig1_regions.py
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

from sahelsst import config as C
from sahelsst.plotting import maps as MP

BASINS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}
SAHEL_C = "#2a7a2a"


def _box(ax, b, ec, lw, ls, *, label=None, lcol=None):
    lon0, lon1, lat0, lat1 = b
    ax.add_patch(mpatches.Rectangle((lon0, lat0), lon1 - lon0, lat1 - lat0, fill=False,
                                    edgecolor=ec, linewidth=lw, linestyle=ls,
                                    transform=MP.PROJ, zorder=6))
    if label:
        ax.text((lon0 + lon1) / 2, (lat0 + lat1) / 2, label, color=lcol or ec,
                ha="center", va="center", fontsize=8, fontweight="bold",
                transform=MP.PROJ, zorder=7)


def main() -> int:
    cfg = C.load_config()
    reg = cfg["regions"]
    gs_sec = cfg["teleconnection_metrics"]["mechanism_sectors"]
    lo_sec = cfg["teleconnection_metrics"]["mechanism_sectors_local"]
    sahel = reg["SAHEL"]["box"]

    fig = plt.figure(figsize=(13.5, 9))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 0.95], width_ratios=[1.25, 1.0],
                          hspace=0.18, wspace=0.16)

    # (A) mundo: cuencas SST + Sahel
    axA = fig.add_subplot(gs[0, :], projection=MP.PROJ)
    MP.make_map_ax(axA, extent=[-180, 55, -38, 52], land=True)
    for b in BASINS:
        _box(axA, reg[b]["box"], COL[b], 2.0, "-", label=b)
    _box(axA, sahel, SAHEL_C, 2.2, "-", label="SAHEL")
    axA.set_title("(A) Diseño MCA — cuencas SST (PAC/ATL/MED) y predictando de precip (Sahel)",
                  fontsize=10.5)

    # (B) África Occidental: dominios de mecanismo (gran escala dashed, local dotted)
    axB = fig.add_subplot(gs[1, 0], projection=MP.PROJ)
    MP.make_map_ax(axB, extent=[-45, 45, -15, 48], land=True)
    for b in BASINS:
        if b != "PAC":                      # PAC gran escala es pan-tropical (no cabe aquí)
            _box(axB, gs_sec[b]["box"], COL[b], 1.8, "--")
        _box(axB, lo_sec[b]["box"], COL[b], 1.6, ":")
    _box(axB, sahel, SAHEL_C, 2.0, "-", label="Sahel")
    axB.set_title("(B) Dominios de mecanismo — gran escala (– –) y local (· ·); "
                  "PAC gran escala = pan-tropical", fontsize=9)
    leg = [mpatches.Patch(ec=COL[b], fc="none", label=b) for b in BASINS] + \
          [plt.Line2D([], [], color="0.3", ls="--", label="gran escala"),
           plt.Line2D([], [], color="0.3", ls=":", label="local"),
           plt.Line2D([], [], color=SAHEL_C, ls="-", label="Sahel (faro)")]
    axB.legend(handles=leg, fontsize=7, loc="upper left", ncol=2, framealpha=0.9)

    # (C) esquema del cubo
    axC = fig.add_subplot(gs[1, 1]); axC.axis("off")
    axC.set_xlim(0, 10); axC.set_ylim(0, 10)
    leads = (1, 2, 3)
    # matriz cuencas (filas) × leads (columnas), con "profundidad" = sistemas
    x0, y0, dx, dy = 1.6, 6.6, 1.7, 1.1
    for i, b in enumerate(BASINS):
        for j, ld in enumerate(leads):
            for d in (0.18, 0.09, 0.0):    # apilado → "× N sistemas"
                axC.add_patch(mpatches.Rectangle((x0 + j * dx + d, y0 - i * dy + d), dx * 0.8,
                              dy * 0.7, fc="none" if d else COL[b], ec="0.3",
                              alpha=1.0 if d == 0 else 0.5, lw=0.8))
        axC.text(x0 - 0.25, y0 - i * dy + dy * 0.35, b, color=COL[b], ha="right", va="center",
                 fontsize=9, fontweight="bold")
    for j, ld in enumerate(leads):
        axC.text(x0 + j * dx + dx * 0.4, y0 + 0.7, f"L{ld}", ha="center", fontsize=8)
    axC.text(x0 + 3 * dx + 0.2, y0 - dy, "× ~18\nsistemas", fontsize=7.5, color="0.3", va="center")
    axC.text(x0 + 1.5 * dx, y0 + 1.5, "cubo de análisis", ha="center", fontsize=9.5,
             fontweight="bold")
    # eje proceso (SST → mecanismo → lluvia)
    axC.annotate("", xy=(8.8, 3.2), xytext=(1.0, 3.2),
                 arrowprops=dict(arrowstyle="-|>", color="0.2", lw=1.8))
    for x, t in ((1.4, "SST\ncuenca"), (5.0, "mecanismo\n(2 firmas)"), (8.3, "lluvia\nSahel")):
        axC.text(x, 2.4, t, ha="center", va="top", fontsize=8)
    axC.text(5.0, 3.5, "proceso", ha="center", fontsize=8.5, style="italic", color="0.2")
    # eje timing (lead)
    axC.annotate("", xy=(8.8, 0.8), xytext=(1.0, 0.8),
                 arrowprops=dict(arrowstyle="-|>", color="0.45", lw=1.5))
    axC.text(5.0, 1.05, "timing: lead 1 → 2 → 3 (degradación)", ha="center", fontsize=8,
             style="italic", color="0.45")
    axC.set_title("(C) Cubo y ejes del análisis", fontsize=10)

    fig.suptitle("F1 — Regiones y diseño del análisis", fontsize=12)
    out = C.repo_root() / "figures" / "diagnostic" / "fig1_regions.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=130, bbox_inches="tight")
    print(f"OK -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
