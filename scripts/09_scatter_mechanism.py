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


def _draw_causal(ax, rows, mlabel):
    """Dibuja el enlace causal mecanismo→footprint en `ax` (IC 2D + relleno=robusto)."""
    for r in rows:
        c = COL[r["basin"]]
        if r["mech_lo"] is not None:                          # barras de error 2D (IC95)
            xerr = [[r["mech"] - r["mech_lo"]], [r["mech_hi"] - r["mech"]]]
            yerr = ([[r["fp_structure"] - r["fp_lo"]], [r["fp_hi"] - r["fp_structure"]]]
                    if r["fp_lo"] is not None else None)
            ax.errorbar(r["mech"], r["fp_structure"], xerr=xerr, yerr=yerr, fmt="none",
                        ecolor=c, elinewidth=0.5, alpha=0.22, zorder=2)
        ax.scatter(r["mech"], r["fp_structure"], marker=BMK[r["basin"]], s=LSZ[r["lead"]],
                   facecolor=c if r["robust"] else "none", edgecolors=c, linewidths=1.0,
                   alpha=0.9, zorder=3)
    xs = np.array([r["mech"] for r in rows if r["passes"]])
    ys = np.array([r["fp_structure"] for r in rows if r["passes"]])
    if len(xs) > 2:
        b1, b0 = np.polyfit(xs, ys, 1)
        rr = np.corrcoef(xs, ys)[0, 1]
        xx = np.linspace(xs.min(), xs.max(), 50)
        ax.plot(xx, b0 + b1 * xx, color="0.3", lw=1.4, ls="--",
                label=f"ajuste (pasan gate): r={rr:+.2f}")
    ax.axhline(0, color="grey", lw=.6); ax.axvline(0, color="grey", lw=.6)
    ax.set_xlim(-0.6, 1); ax.set_ylim(-1, 1)
    ax.set_xlabel(mlabel)
    ax.set_ylabel("fidelidad de ESTRUCTURA del footprint (m1_structure @ÁfrOcc)")
    leg = ([Line2D([], [], marker=BMK[b], color=COL[b], ls="", label=b) for b in BASINS] +
           [Line2D([], [], marker="o", color="0.5", ls="", ms=np.sqrt(LSZ[l]),
                   label=f"lead {l}") for l in (1, 2, 3)] +
           [Line2D([], [], marker="o", mfc="0.4", mec="0.4", ls="", label="relleno: media robusta"),
            Line2D([], [], marker="o", mfc="none", mec="0.4", ls="", label="hueco: IC media cruza 0"),
            Line2D([], [], color="0.3", ls="--", label="ajuste (pasan gate)")])
    ax.legend(handles=leg, fontsize=7, ncol=2, loc="lower right")


def _draw_coherence(ax, rows):
    """Dibuja la coherencia de firmas (gran escala vs local) en `ax`; relleno = robusto."""
    ax.plot([-1, 1], [-1, 1], ls=":", color="0.6", lw=1.0, zorder=1)        # 1:1
    for r in rows:
        c = COL[r["basin"]]
        if r["large_lo"] is not None:                          # barras de error 2D (IC95 por firma)
            ax.errorbar(r["large"], r["local"],
                        xerr=[[r["large"] - r["large_lo"]], [r["large_hi"] - r["large"]]],
                        yerr=[[r["local"] - r["local_lo"]], [r["local_hi"] - r["local"]]],
                        fmt="none", ecolor=c, elinewidth=0.5, alpha=0.22, zorder=2)
        ax.scatter(r["large"], r["local"], marker=BMK[r["basin"]], s=LSZ[r["lead"]],
                   facecolor=c if r["robust"] else "none", edgecolors=c, linewidths=1.0,
                   alpha=0.9, zorder=3)
    ax.axhline(0, color="grey", lw=.6); ax.axvline(0, color="grey", lw=.6)
    ax.set_xlim(-1, 1); ax.set_ylim(-1, 1); ax.set_aspect("equal")
    ax.set_xlabel("fidelidad de mecanismo de GRAN ESCALA")
    ax.set_ylabel("fidelidad de mecanismo LOCAL")
    ax.annotate("ambas firmas\n(mecanismo cerrado)", xy=(0.6, 0.6), fontsize=8, color="0.3",
                ha="center")
    ax.text(0.02, 0.02, "relleno = media robusta (IC95 ∌ 0)\nbarras = IC95 por firma "
            "(X = gran escala, Y = local)", transform=ax.transAxes, fontsize=6.5,
            color="0.4", va="bottom", ha="left")


def _causal(rows, figd, suffix, filt, mlabel, mtag):
    """F7 aislado (un panel): enlace causal mecanismo→footprint con IC."""
    fig, ax = plt.subplots(figsize=(7.8, 6.8))
    _draw_causal(ax, rows, mlabel)
    ax.set_title(f"F7 — enlace causal: mecanismo → respuesta de lluvia (IC95) — {filt}", fontsize=11)
    out = figd / f"scatter_F7_causal{mtag}{suffix}.png"
    fig.savefig(out, dpi=130, bbox_inches="tight")
    print(f"OK -> {out}")
    return 0


def _f7(rows, figd, suffix, filt, mlabel, mtag):
    """F7 de DOS paneles: (a) enlace causal mecanismo→footprint; (b) coherencia de firmas."""
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(14.5, 6.6))
    _draw_causal(axA, rows, mlabel)
    axA.set_title("(a) enlace causal: mecanismo → footprint (IC95)", fontsize=11)
    _draw_coherence(axB, rows)
    axB.set_title("(b) coherencia: gran escala vs local", fontsize=11)
    fig.suptitle(f"F7 — síntesis del mecanismo — {filt}", fontsize=12)
    out = figd / f"fig7_mechanism_synthesis{mtag}{suffix}.png"
    fig.savefig(out, dpi=130, bbox_inches="tight")
    print(f"OK -> {out}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--detrend", action="store_true")
    ap.add_argument("--layout", choices=["pooled", "faceted", "causal", "f7"], default="pooled",
                    help="pooled=exploración; faceted=3 paneles/cuenca; causal=F7 1 panel; "
                         "f7=F7 manuscrito 2 paneles (causal + coherencia)")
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
    pref = MKEY[args.metric]                                  # mean/min/large/local
    # IC bootstrap: mecanismo (combinado) y footprint (M4) — para barras de error en F7
    def _try(path):
        p = mdir / path
        return {(r["system"], r["basin"], r["lead"]): r for r in _read(p)} if p.exists() else {}
    bmech = _try(f"mechanism_boot_combined{suffix}.csv")
    bfoot = _try(f"bootstrap{suffix}.csv")

    # join interno (mecanismo combinado: ncep_s2 ATL/MED no evaluables por falta de q850)
    rows = []
    for k, m in met.items():
        if k not in comb:
            continue
        bm, bf = bmech.get(k), bfoot.get(k)
        rows.append(dict(
            system=k[0], basin=k[1], lead=int(k[2]),
            skill=float(m["acc_index"]),
            fp_structure=float(m["m1_structure"]),
            mech=comb[k][pref],
            large=comb[k]["large"], local=comb[k]["local"],
            passes=m["acc_passes"] == "True",
            mech_lo=float(bm[f"{pref}_lo"]) if bm else None,
            mech_hi=float(bm[f"{pref}_hi"]) if bm else None,
            robust=bool(bm) and int(bm[f"{pref}_crosses_zero"]) == 0,
            fp_lo=float(bf["m1_structure_lo"]) if bf else None,
            fp_hi=float(bf["m1_structure_hi"]) if bf else None,
            large_lo=float(bm["large_lo"]) if bm else None,
            large_hi=float(bm["large_hi"]) if bm else None,
            local_lo=float(bm["local_lo"]) if bm else None,
            local_hi=float(bm["local_hi"]) if bm else None,
        ))
    print(f"join: {len(rows)} celdas (metrics {len(met)} ∩ mecanismo combinado {len(comb)})")

    figd = C.repo_root() / "figures" / "diagnostic"; figd.mkdir(parents=True, exist_ok=True)
    filt = "detrend (atribución)" if args.detrend else "señal completa (primario)"

    if args.layout == "faceted":
        return _faceted(rows, figd, suffix, filt, mlabel, mtag)
    if args.layout == "causal":
        return _causal(rows, figd, suffix, filt, mlabel, mtag)
    if args.layout == "f7":
        return _f7(rows, figd, suffix, filt, mlabel, mtag)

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
