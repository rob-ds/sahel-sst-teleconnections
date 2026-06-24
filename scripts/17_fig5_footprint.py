#!/usr/bin/env python
"""F5 (manuscrito) — teleconexiones de los SISTEMAS (espejo de F2), una fila por cuenca.

Réplica de F2 para los modelos C3S (gate-passers de skill SST a lead `--lead`), promedio
one-model-one-vote (peso igual por sistema, no por miembro → evita que ensembles grandes dominen):
- (1) SST homogénea: composite (media de sistemas) de los patrones por sistema.
- (2) footprint de precip: composite multi-modelo (media de sistemas).
- (3) coeficientes de expansión U (SST), V (precip) del modo 1: envolvente = spread INTER-SISTEMA
  (p10–p90), línea = media one-model-one-vote, obs superpuesto (negro). rUV de la media anotado.

obs (benchmark) está en F2; aquí los sistemas. Requiere scripts/23_mca_expansion.py persistido.

Uso:
    python scripts/17_fig5_footprint.py            # lead 1 (representativo)
    python scripts/17_fig5_footprint.py --lead 1 --detrend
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
from sahelsst.plotting import maps as MP

BASINS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--lead", type=int, default=1)
    ap.add_argument("--detrend", action="store_true")
    args = ap.parse_args()

    cfg = C.load_config()
    suffix = "_detrend" if args.detrend else ""
    mdir = C.data_dir("interim", cfg) / "mca"
    foot = xr.open_dataset(mdir / f"mca_footprints{suffix}.nc").sel(mode=1)["precip_het"]
    exp = xr.open_dataset(mdir / f"mca_expansion{suffix}.nc")
    cells = set(str(c) for c in exp["cell"].values)
    met = list(csv.DictReader(open(C.data_dir("interim", cfg) / "metrics" / f"metrics{suffix}.csv")))
    sahel = cfg["regions"]["SAHEL"]["box"]
    sst_dom = cfg["regression_domains"]["sst"]
    pcp_dom = cfg["regression_domains"]["precip"]["box"]

    # gate-passers por cuenca al lead pedido (skill del índice SST)
    gate = {b: [r["system"] for r in met
                if r["basin"] == b and int(r["lead"]) == args.lead and r["acc_passes"] == "True"]
            for b in BASINS}

    fig = plt.figure(figsize=(15, 9.5))
    gs = fig.add_gridspec(3, 3, width_ratios=[1.25, 1.0, 0.9], hspace=0.28, wspace=0.22)
    yrs = exp["year"].values

    for i, b in enumerate(BASINS):
        sysL = [s for s in gate[b] if f"{s}_{b}_lead{args.lead}" in cells]
        n = len(sysL)
        homog = xr.open_dataset(mdir / f"mca_sst_homog_{b}{suffix}.nc").sel(mode=1)["sst_homog"]
        h_cells = [f"{s}_{b}_lead{args.lead}" for s in sysL]
        f_cells = [f"{s}_{b}_lead{args.lead}" for s in sysL]
        sst_c = homog.sel(cell=h_cells).mean("cell")               # one-model-one-vote
        pcp_c = foot.sel(cell=f_cells).mean("cell")

        # (1) SST homogénea — composite de sistemas
        ax1 = fig.add_subplot(gs[i, 0], projection=MP.PROJ)
        m1 = MP.plot_field(ax1, sst_c, kind="sst")
        MP.region_box(ax1, cfg["regions"][b]["box"], ec=COL[b], lw=1.6, ls="--")
        MP.make_map_ax(ax1, extent=sst_dom[b], labels_bottom=(i == 2))
        if i == 0:
            ax1.set_title("homogeneous SST — system composite", fontsize=10)
        ax1.text(-0.16, 0.5, b, transform=ax1.transAxes, rotation=90, va="center", ha="center",
                 color=COL[b], fontweight="bold", fontsize=12)
        cb1 = fig.colorbar(m1, ax=ax1, orientation="vertical", fraction=0.03, pad=0.02)
        cb1.ax.tick_params(labelsize=6); MP.fmt_cbar(cb1, decimals=1)

        # (2) footprint de precip — composite multi-modelo
        ax2 = fig.add_subplot(gs[i, 1], projection=MP.PROJ)
        m2 = MP.plot_field(ax2, pcp_c, kind="precip")
        MP.region_box(ax2, sahel, ec="k", lw=1.4, ls="-")
        MP.make_map_ax(ax2, extent=pcp_dom, labels_bottom=(i == 2), labels_left=False)
        if i == 0:
            ax2.set_title("rainfall footprint — multi-model composite", fontsize=10)
        ax2.text(0.5, -0.09, f"n = {n} systems", transform=ax2.transAxes, ha="center",
                 va="top", fontsize=8.5)
        cb2 = fig.colorbar(m2, ax=ax2, orientation="vertical", fraction=0.03, pad=0.02)
        cb2.ax.tick_params(labelsize=6); MP.fmt_cbar(cb2, decimals=1)

        # (3) U (SST), V (precip): spread inter-sistema + media one-model-one-vote + obs
        ax3 = fig.add_subplot(gs[i, 2])
        ax3.axhline(0, color="0.7", lw=0.6)
        U = exp["u"].sel(cell=h_cells).values     # (system, year)
        V = exp["v"].sel(cell=f_cells).values
        uo = exp["u"].sel(cell=f"obs_{b}").values
        vo = exp["v"].sel(cell=f"obs_{b}").values
        uM, vM = U.mean(0), V.mean(0)
        ax3.fill_between(yrs, np.percentile(U, 10, 0), np.percentile(U, 90, 0),
                         color=COL[b], alpha=0.18, lw=0)
        ax3.fill_between(yrs, np.percentile(V, 10, 0), np.percentile(V, 90, 0),
                         color="0.5", alpha=0.16, lw=0)
        ax3.plot(yrs, uM, color=COL[b], lw=1.8, label="U (SST), system mean")
        ax3.plot(yrs, vM, color="0.35", lw=1.5, ls="--", label="V (rainfall), system mean")
        ax3.plot(yrs, uo, color="k", lw=1.3, label="U, V obs")
        ax3.plot(yrs, vo, color="k", lw=1.1, ls="--")
        ax3.set_xlim(yrs.min(), yrs.max())
        ruv_sys = np.array([np.corrcoef(U[k], V[k])[0, 1] for k in range(n)])
        ruv = float(np.median(ruv_sys))      # rUV por sistema → mediana (comparable con obs)
        ax3.text(0.03, 0.95, f"rUV (median) = {ruv:+.2f}", transform=ax3.transAxes, va="top",
                 ha="left", fontsize=8.5,
                 bbox=dict(boxstyle="round", fc="white", ec="0.7", alpha=0.85))
        if i == 0:
            ax3.set_title("expansion coefficients U, V (mode 1)", fontsize=10)
            ax3.legend(fontsize=6.5, loc="lower right", framealpha=0.9)
        if i == 2:
            ax3.set_xlabel("year")
        ax3.tick_params(labelsize=7)

    filt = "detrended (attribution)" if args.detrend else "full signal (primary)"
    fig.suptitle(f"Figure 5 — System teleconnections (mirror of Fig. 2): homogeneous SST | rainfall "
                 f"footprint | U,V — lead {args.lead}, {filt}", fontsize=12)
    out = C.repo_root() / "figures" / "diagnostic" / f"fig5_systems_teleconnections_L{args.lead}{suffix}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=130, bbox_inches="tight")
    print(f"OK -> {out}  (gate-passers: " +
          ", ".join(f"{b}={len(gate[b])}" for b in BASINS) + ")")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
