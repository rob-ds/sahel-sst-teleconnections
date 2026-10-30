#!/usr/bin/env python
"""F2 (manuscrito) — teleconexiones OBSERVADAS (benchmark), una fila por cuenca.

Por cuenca (PAC/ATL/MED): (1) patrón SST homogéneo (SST regresada sobre su propio U); (2) footprint
de precip (precip regresada sobre U = faro); (3) series de los coeficientes de expansión U (SST) y
Z (precip; =V de la literatura, renombrado para no chocar con el viento V) del modo 1, con rUZ y SCF
anotados. Solo observación (OISST/GPCC + MCA).

Uso:
    python scripts/18_fig1_obs_teleconnections.py
    python scripts/18_fig1_obs_teleconnections.py --detrend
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

from sahelsst import config as C
from sahelsst.analysis import screening as SC
from sahelsst.analysis import mca_teleconnection as MT
from sahelsst.core import masking as MK
from sahelsst.plotting import maps as MP

BASINS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}


def _obs_uv(cfg, basin, sst, pcp, detrend):
    d = MT._cell_fields(sst, pcp, cfg, basin, detrend=detrend)
    y, _ = MK.drop_nan_columns(d["y_box"].values)
    z, _ = MK.drop_nan_columns(d["z_box"].values)
    u, v = MT._uv_mode1(y, z, d["sidx"].values)
    yrs = np.asarray(d["years"])
    return yrs, u, v


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--detrend", action="store_true")
    MP.add_output_args(ap, 300)
    args = ap.parse_args()

    cfg = C.load_config()
    suffix = "_detrend" if args.detrend else ""
    mdir = C.data_dir("interim", cfg) / "mca"
    sst = SC.load_obs_sst(cfg); pcp = MT.load_obs_precip(cfg)
    foot = xr.open_dataset(mdir / f"mca_footprints{suffix}.nc").sel(mode=1)
    scal = {r["cell"]: r for r in csv.DictReader(open(mdir / f"mca_scalars{suffix}.csv"))
            if r["mode"] == "1"}
    sahel = cfg["regions"]["SAHEL"]["box"]
    sst_dom = cfg["regression_domains"]["sst"]
    pcp_dom = cfg["regression_domains"]["precip"]["box"]

    # extents SST RECORTADOS al aspect COMÚN de precip -> misma proporción, alturas iguales,
    # sin distorsión y SIN huecos (los SST están limitados a su caja; expandir dejaría blanco)
    aspect = (pcp_dom[1] - pcp_dom[0]) / (pcp_dom[3] - pcp_dom[2])
    sst_ext = {b: MP.crop_aspect(sst_dom[b], aspect) for b in BASINS}
    VMAX_S, VMAX_P = 1.0, 0.8                       # rangos de color COMUNES a las tres cuencas

    fig = plt.figure(figsize=(18, 9))
    gs = fig.add_gridspec(4, 3, width_ratios=[1, 1, 0.8],
                          height_ratios=[1, 1, 1, 0.06], hspace=0.16, wspace=0.14)

    m1 = m2 = None
    letters = "abcdefghi"
    for i, b in enumerate(BASINS):
        homog = xr.open_dataset(mdir / f"mca_sst_homog_{b}{suffix}.nc").sel(cell=f"obs_{b}", mode=1)
        sst_h = homog["sst_homog"]; sst_sig = homog["sst_homog_sig"]
        pcp_h = foot["precip_het"].sel(cell=f"obs_{b}")
        sc = scal[f"obs_{b}"]
        yrs, u, v = _obs_uv(cfg, b, sst, pcp, args.detrend)

        # (1) SST homogénea — rango común -1..1
        ax1 = fig.add_subplot(gs[i, 0], projection=MP.PROJ)
        m1 = MP.plot_field(ax1, sst_h, kind="sst", vmax=VMAX_S)
        MP.stipple(ax1, sst_sig, size=6, step=2)
        MP.region_box(ax1, cfg["regions"][b]["box"], ec=COL[b], lw=1.8, ls="--")
        MP.make_map_ax(ax1, extent=sst_ext[b], labels_bottom=(i == 2), label_size=11)
        MP.panel_label(ax1, letters[i * 3])
        ax1.text(-0.20, 0.5, b, transform=ax1.transAxes, rotation=90, va="center", ha="center",
                 color=COL[b], fontweight="bold", fontsize=16)

        # (2) footprint de precip — rango común -0.8..0.8
        ax2 = fig.add_subplot(gs[i, 1], projection=MP.PROJ)
        m2 = MP.plot_field(ax2, pcp_h, kind="precip", vmax=VMAX_P)
        MP.region_box(ax2, sahel, ec="k", lw=1.6, ls="-")
        MP.make_map_ax(ax2, extent=pcp_dom, labels_bottom=(i == 2), labels_left=False, label_size=11)
        MP.panel_label(ax2, letters[i * 3 + 1])

        # (3) series U (SST) y Z (precip)
        ax3 = fig.add_subplot(gs[i, 2])
        ax3.axhline(0, color="0.7", lw=0.6)
        ax3.grid(axis="x", color="0.85", lw=0.6, zorder=0)
        ax3.plot(yrs, u, color=COL[b], lw=1.8, label="U (SST)")
        ax3.plot(yrs, v, color="0.35", lw=1.6, ls="--", label="Z (rainfall)")
        ax3.set_xlim(yrs.min(), yrs.max())
        MP.panel_label(ax3, letters[i * 3 + 2])
        ax3.text(0.97, 0.95, f"rUZ = {float(sc['r_uv']):+.2f}\nSCF = {100*float(sc['scf']):.0f}%",
                 transform=ax3.transAxes, va="top", ha="right", fontsize=11,
                 bbox=dict(boxstyle="round", fc="white", ec="0.7", alpha=0.85))
        if i == 0:
            ax3.legend(fontsize=10, loc="lower right", framealpha=0.9)
        if i == 2:
            ax3.set_xlabel("year", fontsize=12)
        ax3.tick_params(labelsize=11, labelbottom=(i == 2))

    # barras de color HORIZONTALES, una por columna, bajo los paneles
    cax1 = fig.add_subplot(gs[3, 0]); cax2 = fig.add_subplot(gs[3, 1])
    for cax in (cax1, cax2):                        # bajar ligeramente las barras
        p = cax.get_position(); cax.set_position([p.x0, p.y0 - 0.03, p.width, p.height])
    cb1 = fig.colorbar(m1, cax=cax1, orientation="horizontal", ticks=[-1, -0.5, 0, 0.5, 1])
    cb1.set_label("SST anomaly  (°C per σ of U)", fontsize=12)
    cb1.ax.tick_params(labelsize=11)
    cb2 = fig.colorbar(m2, cax=cax2, orientation="horizontal", ticks=[-0.8, -0.4, 0, 0.4, 0.8])
    cb2.set_label("rainfall anomaly  (normalised, per σ of U)", fontsize=12)
    cb2.ax.tick_params(labelsize=11)

    out = MP.figure_dir(args) / f"fig2_obs_teleconnections{suffix}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=args.dpi, bbox_inches="tight")
    print(f"OK -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
