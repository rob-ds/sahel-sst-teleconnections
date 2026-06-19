#!/usr/bin/env python
"""Scatter M3 con el MECANISMO como tercera dimensión (Paso B integrado en D-12/D-13).

Une metrics{,_detrend}.csv (skill ACC + fidelidad de footprint) con mechanism{,_detrend}.csv
(fidelidad de circulación) por (sistema, cuenca, lead) y dibuja la cadena causal completa
skill → mecanismo → footprint en dos paneles:

  (a) Central M3 + mecanismo en COLOR: X = skill (ACC del índice SST), Y = fidelidad de ESTRUCTURA
      del footprint (m1_structure @ÁfrOcc), color = congruencia de mecanismo, marcador = cuenca,
      tamaño = lead, borde = pasa gate ACC.  → "¿el skill se traduce en fidelidad, y la media el
      mecanismo?" (color alto debería acompañar Y alto).
  (b) Enlace causal mecanismo→lluvia: X = congruencia de mecanismo (circulación), Y = fidelidad de
      ESTRUCTURA del footprint. color = cuenca.  → "¿quien reproduce la circulación reproduce la
      respuesta de lluvia?"

PRIMARIO = señal completa; `--detrend` = suplemento de atribución.

Uso:
    python scripts/09_scatter_mechanism.py
    python scripts/09_scatter_mechanism.py --detrend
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
from matplotlib.lines import Line2D

from sahelsst import config as C
from sahelsst.analysis import mechanism as ME

BASINS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}
BMK = {"PAC": "o", "ATL": "s", "MED": "^"}        # marcador = cuenca
LSZ = {1: 130, 2: 80, 3: 45}                          # tamaño = lead (convención: + grande = - lag)
# Spectral_r: divergente SIN blanco (azul=−, verde-amarillo≈0, rojo=+) → todo coloreado
MECH_CMAP = "Spectral_r"; MECH_VMIN, MECH_VMAX = -1.0, 1.0
# métrica de mecanismo a mostrar: combinada (titular) o cada firma por separado (suplementario)
MKEY = {"combined": "mean", "min": "min", "large": "large", "local": "local"}
MLABEL = {"combined": "fidelidad de MECANISMO (media gran escala + local)",
          "min": "fidelidad de MECANISMO (mínimo gran escala/local)",
          "large": "fidelidad de mecanismo de GRAN ESCALA (congruencia)",
          "local": "fidelidad de mecanismo LOCAL (congruencia)"}


def _read(path):
    return list(csv.DictReader(open(path)))


def _faceted(rows, figd, suffix, filt, mlabel, mtag):
    """3 paneles por cuenca, TODOS los leads (tamaño=lead): X=skill, Y=footprint, color=mecanismo."""
    fig, axes = plt.subplots(1, 3, figsize=(16, 5.6), sharex=True, sharey=True)
    sm = plt.cm.ScalarMappable(cmap=MECH_CMAP, norm=plt.Normalize(MECH_VMIN, MECH_VMAX))
    for ax, basin in zip(axes, BASINS):
        sub = [r for r in rows if r["basin"] == basin]
        for r in sub:
            ax.scatter(r["skill"], r["fp_structure"], c=[r["mech"]], cmap=MECH_CMAP,
                       vmin=MECH_VMIN, vmax=MECH_VMAX, s=LSZ[r["lead"]],
                       alpha=0.95 if r["passes"] else 0.4,
                       edgecolors="k" if r["passes"] else "0.6", linewidths=0.7, zorder=3)
        ax.axhline(0, color="grey", lw=.6)
        ax.set_xlim(0, 1); ax.set_ylim(-1, 1)
        ax.set_xlabel("skill — ACC índice SST")
        ax.set_title(basin, fontsize=12, color=COL[basin], fontweight="bold")
    axes[0].set_ylabel("fidelidad de ESTRUCTURA del footprint\n(m1_structure @ÁfrOcc)")
    # leyenda de tamaño=lead (en el primer panel)
    leg = [Line2D([], [], marker="o", color="0.4", ls="", ms=np.sqrt(LSZ[l]), label=f"lead {l}")
           for l in (1, 2, 3)]
    axes[0].legend(handles=leg, fontsize=8, loc="lower right", title="tamaño")
    # anotar MED como contraejemplo
    axes[2].annotate("skill sin mecanismo\n(contraejemplo)", xy=(0.62, -0.05),
                     xytext=(0.30, -0.78), fontsize=8.5, color="#7a3b00",
                     arrowprops=dict(arrowstyle="->", color="#7a3b00", lw=1.0))
    cb = fig.colorbar(sm, ax=axes, fraction=0.022, pad=0.015)
    cb.set_label(mlabel, size=9)
    fig.suptitle(f"F7 (facetado por cuenca, tamaño=lead): skill → mecanismo (color) → footprint "
                 f"— {filt}", fontsize=13)
    out = figd / f"scatter_mechanism_faceted{mtag}{suffix}.png"
    fig.savefig(out, dpi=130, bbox_inches="tight")
    print(f"OK -> {out}")
    return 0


def _causal(rows, figd, suffix, filt, mlabel, mtag):
    """F7 aislado: panel (b) — enlace causal mecanismo → footprint. Color=cuenca, tamaño∝1/lag."""
    fig, ax = plt.subplots(figsize=(7.6, 6.6))
    for r in rows:
        ax.scatter(r["mech"], r["fp_structure"], c=COL[r["basin"]], marker=BMK[r["basin"]],
                   s=LSZ[r["lead"]], alpha=0.9 if r["passes"] else 0.35,
                   edgecolors="k" if r["passes"] else "none", linewidths=0.6, zorder=3)
    xs = np.array([r["mech"] for r in rows if r["passes"]])
    ys = np.array([r["fp_structure"] for r in rows if r["passes"]])
    if len(xs) > 2:
        b1, b0 = np.polyfit(xs, ys, 1)
        rr = np.corrcoef(xs, ys)[0, 1]
        xx = np.linspace(xs.min(), xs.max(), 50)
        ax.plot(xx, b0 + b1 * xx, color="0.3", lw=1.4, ls="--",
                label=f"ajuste (pasan gate): r={rr:+.2f}")
    ax.axhline(0, color="grey", lw=.6); ax.axvline(0, color="grey", lw=.6)
    ax.set_xlim(-0.3, 1); ax.set_ylim(-1, 1)
    ax.set_xlabel(mlabel)
    ax.set_ylabel("fidelidad de ESTRUCTURA del footprint (m1_structure @ÁfrOcc)")
    ax.set_title(f"F7 — enlace causal: mecanismo → respuesta de lluvia — {filt}", fontsize=11)
    leg = ([Line2D([], [], marker=BMK[b], color=COL[b], ls="", label=b) for b in BASINS] +
           [Line2D([], [], marker="o", color="0.5", ls="", ms=np.sqrt(LSZ[l]),
                   label=f"lead {l}") for l in (1, 2, 3)] +
           [Line2D([], [], color="0.3", ls="--", label="ajuste (pasan gate)")])
    ax.legend(handles=leg, fontsize=8, ncol=2, loc="lower right")
    out = figd / f"scatter_F7_causal{mtag}{suffix}.png"
    fig.savefig(out, dpi=130, bbox_inches="tight")
    print(f"OK -> {out}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--detrend", action="store_true")
    ap.add_argument("--layout", choices=["pooled", "faceted", "causal"], default="pooled",
                    help="pooled=2 paneles (a)+(b) [exploración]; faceted=3 paneles por cuenca; "
                         "causal=SOLO panel (b) aislado = F7 (mecanismo→footprint)")
    ap.add_argument("--metric", choices=["combined", "min", "large", "local"], default="combined",
                    help="combined=media; min=mínimo (titular candidato); large/local=cada firma")
    args = ap.parse_args()

    cfg = C.load_config()
    suffix = "_detrend" if args.detrend else ""
    mtag = "" if args.metric == "combined" else f"_{args.metric}"
    mlabel = MLABEL[args.metric]
    mdir = C.data_dir("interim", cfg) / "metrics"

    met = {(r["system"], r["basin"], r["lead"]): r
           for r in _read(mdir / f"metrics{suffix}.csv")}
    comb = ME.combined_mechanism(cfg, detrend=args.detrend)   # media gran escala + local

    # join interno (mecanismo combinado: ncep_s2 ATL/MED no evaluables por falta de q850)
    rows = []
    for k, m in met.items():
        if k not in comb:
            continue
        rows.append(dict(
            system=k[0], basin=k[1], lead=int(k[2]),
            skill=float(m["acc_index"]),
            fp_structure=float(m["m1_structure"]),
            mech=comb[k][MKEY[args.metric]],
            passes=m["acc_passes"] == "True",
        ))
    print(f"join: {len(rows)} celdas (metrics {len(met)} ∩ mecanismo combinado {len(comb)})")

    figd = C.repo_root() / "figures" / "diagnostic"; figd.mkdir(parents=True, exist_ok=True)
    filt = "detrend (atribución)" if args.detrend else "señal completa (primario)"

    if args.layout == "faceted":
        return _faceted(rows, figd, suffix, filt, mlabel, mtag)
    if args.layout == "causal":
        return _causal(rows, figd, suffix, filt, mlabel, mtag)

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(15, 6.5))

    # (a) central M3 + mecanismo en color
    for r in rows:
        axA.scatter(r["skill"], r["fp_structure"], c=[r["mech"]], cmap=MECH_CMAP,
                    vmin=MECH_VMIN, vmax=MECH_VMAX, marker=BMK[r["basin"]],
                    s=LSZ[r["lead"]], alpha=0.9 if r["passes"] else 0.35,
                    edgecolors="k" if r["passes"] else "none", linewidths=0.6, zorder=3)
    axA.axhline(0, color="grey", lw=.6)
    axA.set_xlim(0, 1); axA.set_ylim(-1, 1)
    axA.set_xlabel("skill — ACC del índice de SST de cuenca (D-10)")
    axA.set_ylabel("fidelidad de ESTRUCTURA del footprint (m1_structure @ÁfrOcc)")
    axA.set_title("(a) M3 central + mecanismo en color")
    sm = plt.cm.ScalarMappable(cmap=MECH_CMAP,
                               norm=plt.Normalize(MECH_VMIN, MECH_VMAX))
    cb = fig.colorbar(sm, ax=axA, fraction=0.046, pad=0.02)
    cb.set_label(mlabel, size=9)
    legA = ([Line2D([], [], marker=BMK[b], color="0.3", ls="", label=b) for b in BASINS] +
            [Line2D([], [], marker="o", color="0.3", ls="", ms=np.sqrt(LSZ[l]),
                    label=f"lead {l}") for l in (1, 2, 3)] +
            [Line2D([], [], marker="o", mfc="0.6", mec="k", ls="", label="pasa gate")])
    axA.legend(handles=legA, fontsize=8, ncol=2, loc="lower right")

    # (b) enlace causal mecanismo → footprint
    for r in rows:
        axB.scatter(r["mech"], r["fp_structure"], c=COL[r["basin"]],
                    marker=BMK[r["basin"]], s=LSZ[r["lead"]],
                    alpha=0.9 if r["passes"] else 0.35,
                    edgecolors="k" if r["passes"] else "none", linewidths=0.6, zorder=3)
    # tendencia global (solo celdas que pasan gate)
    xs = np.array([r["mech"] for r in rows if r["passes"]])
    ys = np.array([r["fp_structure"] for r in rows if r["passes"]])
    if len(xs) > 2:
        b1, b0 = np.polyfit(xs, ys, 1)
        rr = np.corrcoef(xs, ys)[0, 1]
        xx = np.linspace(xs.min(), xs.max(), 50)
        axB.plot(xx, b0 + b1 * xx, color="0.3", lw=1.2, ls="--",
                 label=f"ajuste (pasan gate): r={rr:+.2f}")
    axB.axhline(0, color="grey", lw=.6); axB.axvline(0, color="grey", lw=.6)
    axB.set_xlim(-0.3, 1); axB.set_ylim(-1, 1)
    axB.set_xlabel(mlabel)
    axB.set_ylabel("fidelidad de ESTRUCTURA del footprint (m1_structure @ÁfrOcc)")
    axB.set_title("(b) enlace causal: mecanismo → respuesta de lluvia")
    legB = ([Line2D([], [], marker=BMK[b], color=COL[b], ls="", label=b) for b in BASINS] +
            [Line2D([], [], color="0.3", ls="--", label="ajuste (pasan gate)")])
    axB.legend(handles=legB, fontsize=8, loc="lower right")

    fig.suptitle(f"Cadena de fidelidad skill → mecanismo → footprint (modo 1) — {filt}",
                 fontsize=13)
    out = figd / f"scatter_mechanism{mtag}{suffix}.png"
    fig.savefig(out, dpi=130, bbox_inches="tight")
    print(f"OK -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
