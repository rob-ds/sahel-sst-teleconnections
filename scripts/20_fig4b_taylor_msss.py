#!/usr/bin/env python
"""F4 (complemento) — Taylor SST y descomposición MSSS-Murphy del índice de cuenca.

Recomputa el índice de SST (área-media de la caja) por (sistema, cuenca, lead) y obs, y de una sola
llamada `sst_skill.msss` obtiene: correlación R, σ-ratio (amplitud) → coords del **Taylor**; y la
descomposición de **Murphy** MSSS = R² − sesgo_condicional − sesgo_no_condicional. Produce DOS
figuras para comparar cuál usar en el manuscrito:
  - fig4b_taylor_L{lead}.png      : diagrama de Taylor (3 paneles cuenca; punto = sistema).
  - fig4b_msss_L{lead}.png        : barras de MSSS con techo R² y penalizaciones (Murphy).

Uso:
    python scripts/20_fig4b_taylor_msss.py --lead 1
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import xarray as xr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from sahelsst import config as C
from sahelsst.analysis import screening as SC
from sahelsst.analysis import sst_skill as S
from sahelsst.preprocess import pipeline as P

BASINS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}


def _decomp(cfg, basin, system, lead, o_idx):
    spec = SC.basin_spec(cfg, basin)
    h = SC.crop_basin(SC.load_sst(system, lead, cfg), spec)
    h_idx = P.region_mean(h, spec["box"], spec.get("excludes"))
    hi, oi = xr.align(h_idx, o_idx, join="inner")
    return S.msss(hi.values, oi.values)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--lead", type=int, default=1)
    args = ap.parse_args()
    cfg = C.load_config()
    systems = SC.list_systems(cfg)

    # decomposición por cuenca×sistema (lead fijo)
    D = {b: {} for b in BASINS}
    for b in BASINS:
        spec = SC.basin_spec(cfg, b)
        o = SC.crop_basin(SC.load_obs_sst(cfg), spec)
        o_idx = P.region_mean(o, spec["box"], spec.get("excludes"))
        for s in systems:
            try:
                D[b][s] = _decomp(cfg, b, s, args.lead, o_idx)
            except Exception as e:
                print(f"  [skip] {s} {b}: {e}")

    figd = C.repo_root() / "figures" / "diagnostic"; figd.mkdir(parents=True, exist_ok=True)

    # ---------- (1) TAYLOR ----------
    fig = plt.figure(figsize=(15, 5.4))
    for j, b in enumerate(BASINS):
        ax = fig.add_subplot(1, 3, j + 1, projection="polar")
        ax.set_thetamin(0); ax.set_thetamax(90)
        ax.set_theta_zero_location("E"); ax.set_theta_direction(1)
        rmax = 1.6
        ax.set_rlim(0, rmax)
        # rejilla de correlación (radios a R constante)
        for R in (0.2, 0.4, 0.6, 0.8, 0.9, 0.95):
            th = np.arccos(R)
            ax.plot([th, th], [0, rmax], color="0.85", lw=0.6, zorder=0)
            ax.text(th, rmax * 1.02, f"{R}", fontsize=6, color="0.5",
                    ha="center", va="bottom")
        ax.plot(0, 1.0, marker="*", color="k", ms=14, zorder=5)        # referencia (obs)
        for s, d in D[b].items():
            R = float(np.clip(d.correlation, -1, 1)); a = float(d.sigma_ratio)
            ax.plot(np.arccos(R), a, "o", color=COL[b], ms=5, alpha=0.85,
                    mec="0.3", mew=0.4)
        ax.set_title(f"{b}", fontsize=12, color=COL[b], fontweight="bold", pad=14)
        ax.text(np.deg2rad(45), rmax * 1.25, "correlación", fontsize=7, color="0.4",
                ha="center", rotation=-45)
        ax.set_xlabel("σ modelo / σ obs", fontsize=8)
    fig.suptitle(f"F4 (Taylor) — índice de SST por cuenca (★ = obs) — lead {args.lead}", fontsize=12)
    out1 = figd / f"fig4b_taylor_L{args.lead}.png"
    fig.savefig(out1, dpi=130, bbox_inches="tight"); print(f"OK -> {out1}")

    # ---------- (2) MSSS-Murphy ----------
    fig, axes = plt.subplots(1, 3, figsize=(14, 7), sharex=True)
    for j, b in enumerate(BASINS):
        ax = axes[j]
        items = sorted(D[b].items(), key=lambda kv: float(kv[1].msss))
        names = [s for s, _ in items]
        msss = np.array([float(d.msss) for _, d in items])
        r2 = np.array([float(d.correlation) ** 2 for _, d in items])
        y = np.arange(len(names))
        ax.barh(y, msss, color=COL[b], alpha=0.85, height=0.6, label="MSSS")
        ax.plot(r2, y, "k|", ms=10, mew=1.5, label="techo R²")
        ax.axvline(0, color="0.6", lw=0.8)
        ax.set_yticks(y); ax.set_yticklabels(names if j == 0 else [""] * len(names), fontsize=7)
        ax.set_xlim(min(-0.2, msss.min() - 0.05), 1)
        ax.set_title(b, fontsize=12, color=COL[b], fontweight="bold")
        ax.set_xlabel("MSSS (índice SST)")
        if j == 0:
            ax.legend(fontsize=8, loc="lower right")
    fig.suptitle(f"F4 (MSSS-Murphy) — MSSS del índice SST y techo R² (gap = sesgo amplitud+media) — "
                 f"lead {args.lead}", fontsize=12)
    out2 = figd / f"fig4b_msss_L{args.lead}.png"
    fig.savefig(out2, dpi=130, bbox_inches="tight"); print(f"OK -> {out2}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
