#!/usr/bin/env python
"""F4 (manuscrito) — cribado de skill SST (D-10) destilado: matriz sistema × lead por cuenca.

Por cuenca (panel), matriz sistemas × lead del **ACC del índice de SST** (área-media de la caja),
con el **gate de campo** marcado: recuadro verde = NO pasa (field-significance < nivel). Es el INPUT
del estudio (qué sistemas tienen skill de SST), separado del resultado de fidelidad (F6/F7).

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

BASINS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}
CMAP = "RdBu_r"; VMIN, VMAX = -1.0, 1.0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--detrend", action="store_true")
    args = ap.parse_args()

    cfg = C.load_config()
    suffix = "_detrend" if args.detrend else ""
    mdir = C.data_dir("interim", cfg) / "screening"
    rows = list(csv.DictReader(open(mdir / f"sst_screening{suffix}.csv")))
    cell = {(r["system"], r["basin"], int(r["lead"])): r for r in rows}
    systems = sorted({r["system"] for r in rows})

    cmap = plt.get_cmap(CMAP).copy(); cmap.set_bad("0.9")
    norm = plt.Normalize(VMIN, VMAX)
    metrics = [("acc_index", "ACC del índice SST"),
               ("msss_index", "MSSS (Murphy) del índice SST")]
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
                    npass += (r["passes"] == "True")
                    if r["passes"] != "True":        # celda gris = NO pasa el gate (conserva nº)
                        ax.add_patch(plt.Rectangle((k - .5, i - .5), 1, 1, facecolor="0.7",
                                                   alpha=0.8, ec="none", zorder=2))
                    ax.text(k, i, f"{float(r[mkey]):+.2f}", ha="center", va="center",
                            fontsize=6, color="k", zorder=3)
            ax.set_xticks([0, 1, 2])
            ax.set_xticklabels(["L1", "L2", "L3"] if mrow == 1 else [""] * 3, fontsize=8)
            ax.set_yticks(range(len(systems)))
            ax.set_yticklabels(systems if j == 0 else [""] * len(systems), fontsize=7)
            ax.tick_params(length=0)
            if mrow == 0:
                ax.set_title(f"{basin}  ({npass // 1} pasan gate)", fontsize=11,
                             color=COL[basin], fontweight="bold")
        # etiqueta de la métrica a la izquierda de la fila
        axes[mrow, 0].text(-0.55, 0.5, mlabel, transform=axes[mrow, 0].transAxes,
                           rotation=90, va="center", ha="center", fontsize=10, fontweight="bold")

    sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
    cb = fig.colorbar(sm, ax=axes, fraction=0.022, pad=0.02)
    cb.set_label("skill del índice SST (ACC / MSSS; 1 = perfecto, 0 = climatología)", size=9)
    filt = "detrend (atribución)" if args.detrend else "señal completa (primario)"
    fig.suptitle(f"F4 — cribado de skill SST (D-10): ACC (arriba) y MSSS (abajo), sistema × lead — "
                 f"celda gris = NO pasa el gate — {filt}", fontsize=12)
    out = C.repo_root() / "figures" / "diagnostic" / f"fig4_screening{suffix}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=130, bbox_inches="tight")
    print(f"OK -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
