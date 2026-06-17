#!/usr/bin/env python
"""Faro diagnóstico: footprint de precip (M1) OBS vs un sistema, 3 cuencas (MCA Paso A).

Dibuja el mapa de regresión de la precip del Sahel sobre U (modo 1) — el "faro" — para OBS
(fila 1) y un sistema/lead (fila 2), en las tres cuencas (columnas), con stippling de
significación. Sirve para validar por ojo el Paso A y fijar estilo. Diagnóstica → figures/diagnostic/.

Uso:
    python scripts/diag_faro.py                       # ecmwf_s51 lead1, señal completa
    python scripts/diag_faro.py --system norcpm1 --lead 1
    python scripts/diag_faro.py --detrend            # usa el suplemento de atribución
    python scripts/diag_faro.py --mode 2
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import xarray as xr

from sahelsst import config as C
from sahelsst.plotting import maps as MP

BASINS = ("ETPAC", "ETATL", "MED")


def _scalars(path):
    out = {}
    for r in csv.DictReader(open(path)):
        out[(r["cell"], r["mode"])] = r
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--system", default="ecmwf_s51")
    ap.add_argument("--lead", type=int, default=1)
    ap.add_argument("--mode", type=int, default=1)
    ap.add_argument("--detrend", action="store_true")
    args = ap.parse_args()

    cfg = C.load_config()
    suffix = "_detrend" if args.detrend else ""
    mca = C.data_dir("interim", cfg) / "mca"
    ds = xr.open_dataset(mca / f"mca_footprints{suffix}.nc").sel(mode=args.mode)
    sca = _scalars(mca / f"mca_scalars{suffix}.csv")

    sahel_box = cfg["regions"]["SAHEL"]["box"]                 # caja MCA precip (dotted)
    extent = cfg["regression_domains"]["precip"]["box"]        # dominio África Occidental

    rows = [("obs", lambda b: f"obs_{b}"),
            (f"{args.system} L{args.lead}", lambda b: f"{args.system}_{b}_lead{args.lead}")]

    # escala común a toda la figura
    vmax = float(abs(ds["precip_het"]).max())

    fig, axes = plt.subplots(2, 3, figsize=(13, 6.2),
                             subplot_kw={"projection": MP.PROJ})
    m = None
    for i, (rlabel, keyfn) in enumerate(rows):
        for j, basin in enumerate(BASINS):
            ax = axes[i, j]
            cell = keyfn(basin)
            fp = ds["precip_het"].sel(cell=cell)
            sig = ds["precip_het_sig"].sel(cell=cell)
            m = MP.plot_field(ax, fp, kind="precip", vmax=vmax)
            MP.stipple(ax, sig, size=4)
            MP.region_box(ax, sahel_box, lw=1.0, ls="--")
            MP.make_map_ax(ax, extent, land=False,
                           labels_left=(j == 0), labels_bottom=(i == 1))
            sc = sca.get((cell, str(args.mode)), {})
            tag = (f"SCF={float(sc['scf']):.2f} rUV={float(sc['r_uv']):+.2f}"
                   if sc else "")
            if i == 0:
                ax.set_title(f"{basin}\n{tag}", fontsize=9)
            else:
                ax.set_title(tag, fontsize=8)
            if j == 0:
                ax.text(-0.18, 0.5, rlabel, transform=ax.transAxes, rotation=90,
                        va="center", ha="center", fontweight="bold", fontsize=10)

    MP.shared_colorbar(fig, m, axes.ravel().tolist(),
                       label="regresión precip sobre U (std precip / std U)")
    filt = "detrend (atribución)" if args.detrend else "señal completa (primario)"
    fig.suptitle(f"Faro (footprint de precip, modo {args.mode}) — OBS vs {args.system} "
                 f"lead {args.lead} — {filt}", fontsize=12)

    out = C.repo_root() / "figures" / "diagnostic" / \
        f"faro_{args.system}_L{args.lead}_m{args.mode}{suffix}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=130, bbox_inches="tight")
    print("OK ->", out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
