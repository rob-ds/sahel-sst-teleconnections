#!/usr/bin/env python
"""F3 — Taylor SST con MSSS integrado (iso-contornos) por cuenca.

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
from sahelsst.analysis import screening as SC
from sahelsst.analysis import sst_skill as S
from sahelsst.preprocess import pipeline as P

BASINS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}
BMK = {"PAC": "o", "ATL": "s", "MED": "^"}        # marcador = cuenca (concordancia F5/F6/F7)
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
        ax.tick_params(labelsize=9)              # σ-ratio (radial) al tamaño de referencia
        # MSSS como sombreado de color (fondo)
        cs = ax.contourf(TG, RG, MS, levels=np.linspace(-0.4, 1.0, 15), cmap="BrBG", alpha=0.45,
                         zorder=0, extend="min")
        # contornos = RMSE (arcos centrados en ★ obs)
        cl = ax.contour(TG, RG, RMSE, levels=[0.25, 0.5, 0.75, 1.0, 1.25, 1.5], colors="0.35",
                        linewidths=0.6, zorder=1)
        ax.clabel(cl, fontsize=7, fmt="RMSE=%.2f")
        # rejilla de correlación (radios a R constante): líneas tenues, valores en NEGRO
        for R in (0.2, 0.4, 0.6, 0.8, 0.9, 0.95):
            th = np.arccos(R)
            ax.plot([th, th], [0, rmax], color="0.85", lw=0.5, zorder=0.5)
            ax.text(th, rmax * 1.03, f"{R}", fontsize=9, color="k", ha="center", va="bottom")
        ax.plot(0, 1.0, marker="*", color="k", ms=16, zorder=6, clip_on=False)   # ★ obs (completa)
        for (s, ld), d in D[b].items():
            R = float(np.clip(d.correlation, 0, 1)); a = float(d.sigma_ratio)
            passes = gate.get((s, b, ld), False)
            ax.scatter(np.arccos(R), a, s=SZ[ld], marker=BMK[b],
                       facecolor=COL[b] if passes else "none",
                       edgecolor="0.25" if passes else COL[b],
                       linewidths=0.8 if passes else 2.0, alpha=0.9, zorder=4)
        ax.set_title(b, fontsize=12, color=COL[b], fontweight="bold", pad=16)
        ax.text(np.deg2rad(48), rmax * 1.32, "correlation", fontsize=7.5, color="0.4",
                ha="center", rotation=-48)
        ax.set_xlabel("σ model / σ obs", fontsize=8, labelpad=2)

    cbar = fig.colorbar(cs, ax=fig.get_axes(), location="right", fraction=0.018, pad=0.02,
                        extend="min")
    cbar.set_label("MSSS (centred)", fontsize=9); cbar.ax.tick_params(labelsize=8)
    leg = ([Line2D([], [], marker=BMK[b], color=COL[b], ls="", label=b) for b in BASINS] +
           [Line2D([], [], marker="o", color="0.4", ls="", ms=np.sqrt(SZ[l]) * 0.7,
                   label=f"lead {l}") for l in LEADS] +
           [Line2D([], [], marker="o", mfc="0.4", mec="0.4", ls="", label="passes gate"),
            Line2D([], [], marker="o", mfc="none", mec="0.4", ls="", label="fails gate"),
            Line2D([], [], marker="*", color="k", ls="", ms=11, label="obs")])
    fig.legend(handles=leg, fontsize=8, loc="lower center", ncol=9, frameon=False,
               bbox_to_anchor=(0.5, -0.02))
    filt = "detrended (attribution)" if args.detrend else "full signal (primary)"
    fig.suptitle(f"Figure 3 — Taylor diagram of the SST index: angle=correlation, radius=σ-ratio, "
                 f"shading=MSSS, contours=RMSE — {filt}", fontsize=12)
    fig.text(0.5, 0.92, "Shading = MSSS (colorbar); contour arcs = RMSE "
             "(distance to ★ obs = RMSE);  angle = correlation, radius = σ model / σ obs",
             ha="center", fontsize=8, style="italic", color="0.35")
    out = C.repo_root() / "figures" / "diagnostic" / f"fig3_taylor_msss{suffix}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=130, bbox_inches="tight")
    print(f"OK -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
