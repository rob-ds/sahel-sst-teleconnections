#!/usr/bin/env python
"""F6 (embrión) — trayectorias faro: deriva de cada sistema con el lead en el plano skill×footprint.

Por cuenca (panel), cada sistema es una trayectoria que une sus leads 1→2→3 (flecha hacia el lead 3)
en (X=skill ACC de SST, Y=fidelidad de ESTRUCTURA del footprint). La línea se colorea por la
fidelidad de MECANISMO media del sistema → muestra a la vez: cómo se degrada con el lead (deriva),
qué cuenca, y si el mecanismo acompaña.

PRIMARIO = señal completa; `--detrend` = suplemento.

Uso:
    python scripts/10_trajectories.py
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

BASINS = ("ETPAC", "ETATL", "MED")
COL = {"ETPAC": "#d1495b", "ETATL": "#3a7ca5", "MED": "#e3a008"}
# Spectral_r: divergente SIN blanco (azul=−, verde-amarillo≈0, rojo=+) → todo coloreado
MECH_CMAP = "Spectral_r"; MECH_VMIN, MECH_VMAX = -1.0, 1.0
# convención GLOBAL de tamaño: más grande = menos lag (lead 1 mayor, encoge con el lag)
SZ = {1: 130, 2: 80, 3: 40}          # nube (puntos individuales, opacos)
MSZ = {1: 340, 2: 240, 3: 150}       # rombo del multi-modelo medio (con transparencia)


def _read(path):
    return list(csv.DictReader(open(path)))


def _scatter(ax, basin, traj, cmap, norm, *, ylabel=False, legend=False):
    """Nube (todos los modelos×leads, tamaño=lead) + flecha del multi-modelo medio L1→L3."""
    from matplotlib.lines import Line2D
    for (b, _), pts in traj.items():
        if b != basin:
            continue
        for (ld, x, y, mc) in pts:
            ax.scatter(x, y, s=SZ[ld], c=[mc], cmap=cmap, norm=norm, alpha=0.9,
                       edgecolors="0.35", linewidths=0.5, zorder=2)
    mean = []
    for ld in (1, 2, 3):
        cs = [p for (b, _), v in traj.items() if b == basin for p in v if p[0] == ld]
        if cs:
            mean.append((ld, np.mean([c[1] for c in cs]), np.mean([c[2] for c in cs]),
                         np.mean([c[3] for c in cs])))
    mx = [m[1] for m in mean]; my = [m[2] for m in mean]
    ax.plot(mx, my, "-", color="0.2", lw=2.4, alpha=0.6, zorder=4, solid_capstyle="round")
    if len(mean) >= 2:
        ax.annotate("", xy=(mx[-1], my[-1]), xytext=(mx[-2], my[-2]),
                    arrowprops=dict(arrowstyle="-|>", color="0.2", lw=2.4, alpha=0.6,
                                    mutation_scale=20), zorder=4)
    for (ld, x, y, mc) in mean:
        ax.scatter(x, y, s=MSZ[ld], c=[mc], cmap=cmap, norm=norm, marker="D", alpha=0.5,
                   edgecolors="k", linewidths=1.6, zorder=7)
        ax.annotate(f"L{ld}", (x, y), fontsize=8.5, fontweight="bold",
                    xytext=(7, 7), textcoords="offset points", zorder=8)
    ax.axhline(0, color="grey", lw=.6)
    ax.set_xlim(0, 1); ax.set_ylim(-1, 1)
    ax.set_xlabel("skill — ACC índice SST")
    if ylabel:
        ax.set_ylabel("fidelidad de ESTRUCTURA\ndel footprint (m1_structure)")
    if legend:
        leg = ([Line2D([], [], marker="o", color="0.5", ls="", ms=np.sqrt(SZ[l]),
                       label=f"lead {l}") for l in (1, 2, 3)] +
               [Line2D([], [], marker="D", mfc="0.6", mec="k", ls="", ms=10, alpha=0.6,
                       label="multi-modelo medio")])
        ax.legend(handles=leg, fontsize=7, loc="lower right", framealpha=0.9)


def _fingerprint(ax, basin, cell, systems, cmap, norm, *, ylabels=False):
    """Matriz sistemas×lead de la cuenca: color=mecanismo, nº=valor; gris = no pasa gate ACC."""
    Z = np.full((len(systems), 3), np.nan)
    for i, s in enumerate(systems):
        for j, ld in enumerate((1, 2, 3)):
            if (s, basin, ld) in cell:
                Z[i, j] = cell[(s, basin, ld)][0]
    cmap = cmap.copy(); cmap.set_bad("0.9")     # gris claro = celda ausente (≠ blanco de valor 0)
    ax.imshow(Z, cmap=cmap, norm=norm, aspect="auto")
    for i, s in enumerate(systems):
        for j, ld in enumerate((1, 2, 3)):
            if (s, basin, ld) not in cell:
                continue
            val, passes = cell[(s, basin, ld)]
            if not passes:                       # no pasa gate ACC → tapa gris (conserva nº)
                ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, facecolor="0.65",
                                           alpha=0.75, ec="none", zorder=2))
            ax.text(j, i, f"{val:+.2f}", ha="center", va="center", fontsize=6,
                    color="k", zorder=3)
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["L1", "L2", "L3"], fontsize=8)
    ax.set_yticks(range(len(systems)))
    ax.set_yticklabels([s if ylabels else "" for s in systems], fontsize=7)
    ax.tick_params(length=0)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--detrend", action="store_true")
    ap.add_argument("--no-fingerprint", action="store_true",
                    help="solo trayectorias (sin la matriz sistemas×lead); por defecto = compuesto")
    ap.add_argument("--cmap", default=MECH_CMAP, help="colormap del mecanismo (prueba de estilo)")
    args = ap.parse_args()

    cfg = C.load_config()
    suffix = "_detrend" if args.detrend else ""
    mdir = C.data_dir("interim", cfg) / "metrics"
    met = {(r["system"], r["basin"], r["lead"]): r for r in _read(mdir / f"metrics{suffix}.csv")}
    mech = {(r["system"], r["basin"], r["lead"]): r for r in _read(mdir / f"mechanism{suffix}.csv")}

    # agrupar por (cuenca, sistema) → trayectoria; y lookup plano por celda (mech + gate)
    traj = {}
    cell = {}
    for k, m in met.items():
        if k not in mech:
            continue
        sys_, basin, lead = k[0], k[1], int(k[2])
        mc = float(mech[k]["mech_congruence"])
        traj.setdefault((basin, sys_), []).append(
            (lead, float(m["acc_index"]), float(m["m1_structure"]), mc))
        cell[(sys_, basin, lead)] = (mc, m["acc_passes"] == "True")
    for v in traj.values():
        v.sort()
    systems = sorted({s for (_, s) in traj})

    figd = C.repo_root() / "figures" / "diagnostic"; figd.mkdir(parents=True, exist_ok=True)
    filt = "detrend (atribución)" if args.detrend else "señal completa (primario)"
    cmap = plt.get_cmap(args.cmap); norm = plt.Normalize(MECH_VMIN, MECH_VMAX)
    ctag = "" if args.cmap == MECH_CMAP else f"_{args.cmap}"   # tag de prueba de estilo

    if not args.no_fingerprint:
        fig = plt.figure(figsize=(16, 11))
        gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.55], hspace=0.16, wspace=0.1)
        for j, basin in enumerate(BASINS):
            axs = fig.add_subplot(gs[0, j])
            _scatter(axs, basin, traj, cmap, norm, ylabel=(j == 0), legend=(j == 0))
            axs.set_title(basin, fontsize=12, color=COL[basin], fontweight="bold")
            axf = fig.add_subplot(gs[1, j])
            _fingerprint(axf, basin, cell, systems, cmap, norm, ylabels=(j == 0))
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
        cb = fig.colorbar(sm, ax=fig.axes, fraction=0.016, pad=0.02)
        cb.set_label("fidelidad de MECANISMO (congruencia de circulación)", size=9)
        fig.suptitle(f"F6: trayectorias (arriba) + valores por sistema (abajo) — {filt}",
                     fontsize=13)
        out = figd / f"trajectories_fingerprint{suffix}{ctag}.png"
    else:
        fig, axes = plt.subplots(1, 3, figsize=(16, 5.6), sharex=True, sharey=True)
        for ax, basin in zip(axes, BASINS):
            _scatter(ax, basin, traj, cmap, norm, ylabel=(basin == BASINS[0]),
                     legend=(basin == BASINS[0]))
            ax.set_title(basin, fontsize=12, color=COL[basin], fontweight="bold")
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
        cb = fig.colorbar(sm, ax=axes, fraction=0.022, pad=0.015)
        cb.set_label("fidelidad de MECANISMO media (congruencia)", size=9)
        fig.suptitle(f"F6 (trayectorias faro): deriva con el lead en skill×footprint — {filt}",
                     fontsize=13)
        out = figd / f"trajectories{suffix}.png"

    fig.savefig(out, dpi=130, bbox_inches="tight")
    print(f"OK -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
