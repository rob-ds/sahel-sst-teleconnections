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

BASINS = ("ETPAC", "ETATL", "MED")
COL = {"ETPAC": "#d1495b", "ETATL": "#3a7ca5", "MED": "#e3a008"}
BMK = {"ETPAC": "o", "ETATL": "s", "MED": "^"}        # marcador = cuenca
LSZ = {1: 45, 2: 80, 3: 130}                          # tamaño = lead
MECH_CMAP = "viridis"; MECH_VMIN, MECH_VMAX = -0.2, 1.0


def _read(path):
    return list(csv.DictReader(open(path)))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--detrend", action="store_true")
    args = ap.parse_args()

    cfg = C.load_config()
    suffix = "_detrend" if args.detrend else ""
    mdir = C.data_dir("interim", cfg) / "metrics"

    met = {(r["system"], r["basin"], r["lead"]): r
           for r in _read(mdir / f"metrics{suffix}.csv")}
    mech = {(r["system"], r["basin"], r["lead"]): r
            for r in _read(mdir / f"mechanism{suffix}.csv")}

    # join interno (mecanismo tiene 156: ncep_s2 ETATL/MED no evaluables)
    rows = []
    for k, m in met.items():
        if k not in mech:
            continue
        rows.append(dict(
            system=k[0], basin=k[1], lead=int(k[2]),
            skill=float(m["acc_index"]),
            fp_structure=float(m["m1_structure"]),
            mech=float(mech[k]["mech_congruence"]),
            passes=m["acc_passes"] == "True",
        ))
    print(f"join: {len(rows)} celdas (metrics {len(met)} ∩ mechanism {len(mech)})")

    figd = C.repo_root() / "figures" / "diagnostic"; figd.mkdir(parents=True, exist_ok=True)
    filt = "detrend (atribución)" if args.detrend else "señal completa (primario)"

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
    cb.set_label("fidelidad de MECANISMO (congruencia de circulación)", size=9)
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
    axB.set_xlabel("fidelidad de MECANISMO (congruencia de circulación)")
    axB.set_ylabel("fidelidad de ESTRUCTURA del footprint (m1_structure @ÁfrOcc)")
    axB.set_title("(b) enlace causal: mecanismo → respuesta de lluvia")
    legB = ([Line2D([], [], marker=BMK[b], color=COL[b], ls="", label=b) for b in BASINS] +
            [Line2D([], [], color="0.3", ls="--", label="ajuste (pasan gate)")])
    axB.legend(handles=legB, fontsize=8, loc="lower right")

    fig.suptitle(f"Cadena de fidelidad skill → mecanismo → footprint (modo 1) — {filt}",
                 fontsize=13)
    out = figd / f"scatter_mechanism{suffix}.png"
    fig.savefig(out, dpi=130, bbox_inches="tight")
    print(f"OK -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
