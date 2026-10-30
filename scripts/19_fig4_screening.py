#!/usr/bin/env python
"""S1 (suplementaria de F4) — cribado de skill SST (D-10): matriz sistema × lead por cuenca.

Por cuenca (panel), matriz sistemas × lead del **ACC del índice de SST** (área-media de la caja),
con el **gate de campo** marcado: celda GRIS = NO pasa (field-significance < nivel). Es el INPUT
del estudio (qué sistemas tienen skill de SST), separado del resultado de fidelidad. Salida figS1_.

Datos: data/interim/screening/sst_screening{,_detrend}.csv (`04_screen_sst.py`, D-10).

Uso:
    python scripts/19_fig4_screening.py
    python scripts/19_fig4_screening.py --detrend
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
from sahelsst import systems as SY

BASINS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}
CMAP = "RdBu_r"; VMIN, VMAX = -1.0, 1.0
plt.rcParams["hatch.linewidth"] = 0.6        # diagonales finas (gate ACC), igual que F6


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--detrend", action="store_true")
    MP.add_output_args(ap, 600)
    args = ap.parse_args()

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
    fig, axes = plt.subplots(2, 3, figsize=(13, 15))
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
                    # lenguaje visual de F6: color pleno SIEMPRE + borde negro fino
                    ax.add_patch(plt.Rectangle((k - .5, i - .5), 1, 1, fill=False,
                                               edgecolor="k", linewidth=0.5, zorder=4))
                    if passes:                       # significativo (pasa gate) → sello triangular ↗
                        t = 0.34
                        ax.add_patch(plt.Polygon([(k + .5 - t, i - .5), (k + .5, i - .5),
                                                  (k + .5, i - .5 + t)], closed=True,
                                                 facecolor="k", edgecolor="none", zorder=5))
                    else:                            # NO pasa gate → hatch diagonal (conserva color)
                        ax.add_patch(plt.Rectangle((k - .5, i - .5), 1, 1, fill=False, hatch="/////",
                                                   edgecolor="k", linewidth=0, zorder=3.5))
                    ax.text(k, i, f"{float(r[mkey]):+.2f}", ha="center", va="center",
                            fontsize=8.5, color="k", zorder=6)
            ax.set_xticks([0, 1, 2])
            ax.set_xticklabels(["L1", "L2", "L3"] if mrow == 1 else [""] * 3, fontsize=8)
            ax.set_yticks(range(len(systems)))
            ax.set_yticklabels(labels if j == 0 else [""] * len(systems), fontsize=7)
            ax.tick_params(length=0)
            if mrow == 0:
                ax.set_title(f"{basin}  ({npass} pass gate)", fontsize=11,
                             color=COL[basin], fontweight="bold")
            ax.text(0.0, 1.015, f"({'abcdef'[mrow * 3 + j]})", transform=ax.transAxes,
                    va="bottom", ha="left", fontsize=12, fontweight="bold")
        # etiqueta de la métrica a la izquierda de la fila
        axes[mrow, 0].text(-0.62, 0.5, mlabel, transform=axes[mrow, 0].transAxes,
                           rotation=90, va="center", ha="center", fontsize=14, fontweight="bold")

    sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
    cb = fig.colorbar(sm, ax=axes, location="bottom", orientation="horizontal",
                      fraction=0.030, pad=0.05, shrink=0.45, aspect=40)
    cb.set_label("SST-index skill (ACC / MSSS; 1 = perfect, 0 = climatology)", size=12)
    cb.ax.tick_params(labelsize=10)
    # sin título embebido: número de figura, "grey = fails gate" y señal/detrend → al caption
    out = MP.figure_dir(args) / f"figS1_screening{suffix}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=args.dpi, bbox_inches="tight")
    print(f"OK -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
