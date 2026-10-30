#!/usr/bin/env python
"""F4 — Taylor SST con MSSS integrado (iso-contornos) por cuenca.

Recomputa el índice de SST (área-media de la caja) por (sistema, cuenca, lead) y obs; de una llamada
`sst_skill.msss` saca correlación R y σ-ratio a (coords del Taylor) y el MSSS-Murphy. El **MSSS se
integra como iso-contornos** en el Taylor, porque MSSS_centrado = 2·a·R − a² es función de (R, a)
(techo MSSS = R² en a = R). Cada punto = sistema×lead (tamaño = lead; relleno = pasa gate, hueco =
no). ★ = obs (R=1, a=1). Una sola figura reúne correlación, amplitud, RMSE (distancia), MSSS y gate.

Uso:
    python scripts/20_fig4b_taylor_msss.py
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
from sahelsst.analysis import screening as SC
from sahelsst.analysis import sst_skill as S
from sahelsst.preprocess import pipeline as P

BASINS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}
BMK = {"PAC": "o", "ATL": "s", "MED": "^"}        # marcador = cuenca (concordancia F6/F7/F8)
LEADS = (1, 2, 3)
SZ = {1: 85, 2: 45, 3: 22}      # tamaño = lead (convención: + grande = - lag)


def _decomp(cfg, basin, system, lead, o_idx):
    spec = SC.basin_spec(cfg, basin)
    h = SC.crop_basin(SC.load_sst(system, lead, cfg), spec)
    h_idx = P.region_mean(h, spec["box"], spec.get("excludes"))
    hi, oi = xr.align(h_idx, o_idx, join="inner")
    return S.msss(hi.values, oi.values)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--detrend", action="store_true")
    MP.add_output_args(ap, 600)
    args = ap.parse_args()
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

    # volcado de las coordenadas del Taylor (chequeo cruzado vs acc_index de sst_screening.csv)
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
    MS = 2 * RG * np.cos(TG) - RG ** 2          # MSSS centrado = 2aR - a^2 (sombreado de color)
    RMSE = np.sqrt(RG ** 2 + 1 - 2 * RG * np.cos(TG))   # RMSE normalizada (arcos centrados en obs)

    fig = plt.figure(figsize=(15.5, 5.8))
    cs = None
    for j, b in enumerate(BASINS):
        ax = fig.add_subplot(1, 3, j + 1, projection="polar")
        ax.set_thetamin(0); ax.set_thetamax(90)
        ax.set_theta_zero_location("E"); ax.set_theta_direction(1)
        ax.set_rlim(0, rmax)
        ax.set_xticks([])                        # fuera las marcas/líneas de grados (0–90°)
        ax.tick_params(axis="y", labelsize=10, pad=7)   # σ-ratio (radial): + grande y separada
        ax.yaxis.grid(True, color="0.55", linewidth=0.7, alpha=0.9)   # círculos de σ más oscuros
        # MSSS como sombreado de color (fondo)
        cs = ax.contourf(TG, RG, MS, levels=np.linspace(-0.4, 1.0, 15), cmap="BrBG", alpha=0.45,
                         zorder=0, extend="min")
        # contornos = RMSE (arcos centrados en ★ obs)
        cl = ax.contour(TG, RG, RMSE, levels=[0.25, 0.5, 0.75, 1.0, 1.25, 1.5], colors="0.35",
                        linewidths=0.6, zorder=1)
        ax.clabel(cl, fontsize=8.5, fmt="RMSE=%.2f")
        # rejilla de correlación (radios a R constante): líneas tenues, valores en NEGRO
        for R in (0.2, 0.4, 0.6, 0.8, 0.9, 0.95):
            th = np.arccos(R)
            ax.plot([th, th], [0, rmax], color="0.55", lw=0.7, zorder=0.5)
            ax.text(th, rmax * 1.06, f"{R}", fontsize=10, color="k", ha="center", va="center")
        ax.plot(0, 1.0, marker="*", color="k", ms=16, zorder=6, clip_on=False)   # ★ obs (completa)
        for (s, ld), d in D[b].items():
            R = float(np.clip(d.correlation, 0, 1)); a = float(d.sigma_ratio)
            passes = gate.get((s, b, ld), False)
            ax.scatter(np.arccos(R), a, s=SZ[ld], marker=BMK[b],
                       facecolor=COL[b] if passes else "none",
                       edgecolor="0.25" if passes else COL[b],
                       linewidths=0.6 if passes else 1.6, alpha=0.85, zorder=4)
        ax.set_title(b, fontsize=13, color=COL[b], fontweight="bold", pad=18)
        ax.text(np.deg2rad(45), rmax * 1.13, "correlation", fontsize=11, color="k",
                ha="center", va="center", rotation=-45)
        ax.set_xlabel("σ model / σ obs", fontsize=11, labelpad=30)
        ax.text(0.02, 0.97, f"({'abc'[j]})", transform=ax.transAxes, va="top", ha="left",
                fontsize=13, fontweight="bold", zorder=10,
                bbox=dict(boxstyle="square,pad=0.2", fc="white", ec="0.4", alpha=1.0))

    cbar = fig.colorbar(cs, ax=fig.get_axes(), location="right", fraction=0.026, pad=0.02,
                        shrink=0.9, extend="min")
    cbar.set_label("MSSS (centred)", fontsize=12); cbar.ax.tick_params(labelsize=10)
    leg = ([Line2D([], [], marker=BMK[b], color=COL[b], ls="", label=b) for b in BASINS] +
           [Line2D([], [], marker="o", color="0.4", ls="", ms=np.sqrt(SZ[l]) * 0.8,
                   label=f"lead {l}") for l in LEADS] +
           [Line2D([], [], marker="o", mfc="0.4", mec="0.4", ls="", ms=9, label="passes gate"),
            Line2D([], [], marker="o", mfc="none", mec="0.4", ls="", ms=9, label="fails gate"),
            Line2D([], [], marker="*", color="k", ls="", ms=14, label="obs")])
    fig.legend(handles=leg, fontsize=11, loc="lower center", ncol=9, frameon=False,
               columnspacing=1.4, handletextpad=0.4, bbox_to_anchor=(0.5, 0.03))
    # nota de método (shading=MSSS, arcos=RMSE, ángulo=correlación, radio=σ-ratio) → va al CAPTION
    out = MP.figure_dir(args) / f"fig4_taylor_msss{suffix}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=args.dpi, bbox_inches="tight")
    print(f"OK -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
