#!/usr/bin/env python
"""F2 (manuscrito) — teleconexiones OBSERVADAS (benchmark), una fila por cuenca.

Por cuenca (PAC/ATL/MED): (1) patrón SST homogéneo (SST regresada sobre su propio U); (2) footprint
de precip (precip regresada sobre U = faro); (3) series de los coeficientes de expansión U (SST) y
V (precip) del modo 1, con rUV y SCF anotados. Solo observación (OISST/GPCC + MCA).

Uso:
    python scripts/18_fig2_obs_teleconnections.py
    python scripts/18_fig2_obs_teleconnections.py --detrend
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

    fig = plt.figure(figsize=(15, 9.5))
    gs = fig.add_gridspec(3, 3, width_ratios=[1.25, 1.0, 0.9], hspace=0.28, wspace=0.22)

    for i, b in enumerate(BASINS):
        homog = xr.open_dataset(mdir / f"mca_sst_homog_{b}{suffix}.nc").sel(cell=f"obs_{b}", mode=1)
        sst_h = homog["sst_homog"]; sst_sig = homog["sst_homog_sig"]
        pcp_h = foot["precip_het"].sel(cell=f"obs_{b}")
        sc = scal[f"obs_{b}"]
        yrs, u, v = _obs_uv(cfg, b, sst, pcp, args.detrend)

        # (1) SST homogénea
        ax1 = fig.add_subplot(gs[i, 0], projection=MP.PROJ)
        m1 = MP.plot_field(ax1, sst_h, kind="sst")
        MP.stipple(ax1, sst_sig, size=1.5, step=3)
        MP.region_box(ax1, cfg["regions"][b]["box"], ec=COL[b], lw=1.6, ls="--")
        MP.make_map_ax(ax1, extent=sst_dom[b], labels_bottom=(i == 2))
        if i == 0:
            ax1.set_title("homogeneous SST (on U)", fontsize=10)
        ax1.text(-0.16, 0.5, b, transform=ax1.transAxes, rotation=90, va="center", ha="center",
                 color=COL[b], fontweight="bold", fontsize=12)
        cb1 = fig.colorbar(m1, ax=ax1, orientation="vertical", fraction=0.03, pad=0.02)
        cb1.ax.tick_params(labelsize=6); MP.fmt_cbar(cb1, decimals=1)

        # (2) footprint de precip
        ax2 = fig.add_subplot(gs[i, 1], projection=MP.PROJ)
        m2 = MP.plot_field(ax2, pcp_h, kind="precip")
        MP.region_box(ax2, sahel, ec="k", lw=1.4, ls="-")
        MP.make_map_ax(ax2, extent=pcp_dom, labels_bottom=(i == 2), labels_left=False)
        if i == 0:
            ax2.set_title("rainfall footprint (on U)", fontsize=10)
        cb2 = fig.colorbar(m2, ax=ax2, orientation="vertical", fraction=0.03, pad=0.02)
        cb2.ax.tick_params(labelsize=6); MP.fmt_cbar(cb2, decimals=1)

        # (3) series U (SST) y V (precip)
        ax3 = fig.add_subplot(gs[i, 2])
        ax3.axhline(0, color="0.7", lw=0.6)
        ax3.plot(yrs, u, color=COL[b], lw=1.6, label="U (SST)")
        ax3.plot(yrs, v, color="0.35", lw=1.4, ls="--", label="V (rainfall)")
        ax3.set_xlim(yrs.min(), yrs.max())
        ax3.text(0.03, 0.95, f"rUV = {float(sc['r_uv']):+.2f}\nSCF = {100*float(sc['scf']):.0f}%",
                 transform=ax3.transAxes, va="top", ha="left", fontsize=8.5,
                 bbox=dict(boxstyle="round", fc="white", ec="0.7", alpha=0.85))
        if i == 0:
            ax3.set_title("expansion coefficients U, V (mode 1)", fontsize=10)
            ax3.legend(fontsize=7, loc="lower right", framealpha=0.9)
        if i == 2:
            ax3.set_xlabel("year")
        ax3.tick_params(labelsize=7)

    filt = "detrended" if args.detrend else "full signal"
    fig.suptitle(f"Figure 2 — Observed teleconnections (benchmark): homogeneous SST | rainfall footprint | U,V — "
                 f"{filt}", fontsize=12)
    out = C.repo_root() / "figures" / "diagnostic" / f"fig2_obs_teleconnections{suffix}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=130, bbox_inches="tight")
    print(f"OK -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
