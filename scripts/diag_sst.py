#!/usr/bin/env python
"""Mapa SST diagnóstico: patrón homogéneo de SST (regresión de SST sobre U) OBS vs sistema.

Para cada cuenca (columna) en su PROPIO dominio, dibuja la SST regresada sobre U (modo dado)
— el patrón de SST del modo de covariabilidad — para OBS (fila 1) y un sistema/lead (fila 2),
con stippling de significación. Calcula el MCA al vuelo (los patrones SST no se persisten porque
viven en mallas distintas por cuenca). Diagnóstica → figures/diagnostic/.

Uso:
    python scripts/diag_sst.py --system ecmwf_s51 --lead 1
    python scripts/diag_sst.py --mode 2 --detrend
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from sahelsst import config as C
from sahelsst.analysis import screening as SC
from sahelsst.analysis import mca_teleconnection as MT
from sahelsst.plotting import maps as MP

BASINS = ("ETPAC", "ETATL", "MED")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--system", default="ecmwf_s51")
    ap.add_argument("--lead", type=int, default=1)
    ap.add_argument("--mode", type=int, default=1)
    ap.add_argument("--detrend", action="store_true")
    ap.add_argument("--n-permutations", type=int, default=300)
    args = ap.parse_args()

    cfg = C.load_config()
    mi = args.mode - 1
    sst_obs = SC.load_obs_sst(cfg)
    pcp_obs = MT.load_obs_precip(cfg)

    # calcular celdas (obs + sistema) por cuenca
    cells = {}
    for basin in BASINS:
        cells[("obs", basin)] = MT.mca_cell(
            "obs", basin, 0, cfg=cfg, sst_obs=sst_obs, precip_obs=pcp_obs,
            detrend=args.detrend, n_permutations=args.n_permutations)
        cells[(args.system, basin)] = MT.mca_cell(
            args.system, basin, args.lead, cfg=cfg,
            detrend=args.detrend, n_permutations=args.n_permutations)

    # escala simétrica POR CUENCA (columna): ENSO no aplasta a ETATL/MED
    vmax = {b: max(float(abs(cells[(s, b)].sst_homog.isel(mode=mi)).max())
                   for s in ("obs", args.system)) for b in BASINS}

    rows = [("obs", "obs"), (f"{args.system} L{args.lead}", args.system)]
    fig, axes = plt.subplots(2, 3, figsize=(14, 6.4),
                             subplot_kw={"projection": MP.PROJ})
    col_mappable = {}
    for i, (rlabel, sysk) in enumerate(rows):
        for j, basin in enumerate(BASINS):
            ax = axes[i, j]
            cell = cells[(sysk, basin)]
            box = cfg["regions"][basin]["box"]                 # caja MCA (dashed)
            ext = cfg["regression_domains"]["sst"][basin]      # dominio de regresión
            field = cell.sst_homog.isel(mode=mi)
            sig = cell.sst_homog_sig.isel(mode=mi)
            m = MP.plot_field(ax, field, kind="sst", vmax=vmax[basin])
            col_mappable[j] = m
            MP.stipple(ax, sig, size=2, step=2)
            MP.region_box(ax, box, lw=1.1, ls="--")
            MP.make_map_ax(ax, ext, land=True,
                           labels_left=(j == 0), labels_bottom=(i == 1))
            tag = f"SCF={float(cell.scf[mi]):.2f} rUV={float(cell.r_uv[mi]):+.2f}"
            ax.set_title((f"{basin}\n" if i == 0 else "") + tag, fontsize=9)
            if j == 0:
                ax.text(-0.18, 0.5, rlabel, transform=ax.transAxes, rotation=90,
                        va="center", ha="center", fontweight="bold", fontsize=10)

    # una colorbar por columna (escala propia de cada cuenca)
    for j in range(3):
        cb = fig.colorbar(col_mappable[j], ax=[axes[0, j], axes[1, j]],
                          orientation="horizontal", fraction=0.05, pad=0.08)
        cb.ax.tick_params(labelsize=7)
        MP.fmt_cbar(cb, decimals=1)
    fig.text(0.5, 0.02, "regresión SST sobre U (°C / std U) — escala propia por cuenca",
             ha="center", fontsize=9)
    filt = "detrend (atribución)" if args.detrend else "señal completa (primario)"
    fig.suptitle(f"Patrón SST homogéneo (modo {args.mode}) — OBS vs {args.system} "
                 f"lead {args.lead} — {filt}", fontsize=12)

    suffix = "_detrend" if args.detrend else ""
    out = C.repo_root() / "figures" / "diagnostic" / \
        f"sst_{args.system}_L{args.lead}_m{args.mode}{suffix}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=130, bbox_inches="tight")
    print("OK ->", out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
