#!/usr/bin/env python
"""F4 (manuscrito) — teleconexiones de los SISTEMAS (espejo de F1), una fila por cuenca.

Réplica de F1 para los modelos C3S (gate-passers de skill SST a lead `--lead`), promedio
one-model-one-vote (peso igual por sistema):
- (1) SST homogénea: composite (media de sistemas); stippling = ≥12/16 sistemas con la regresión
  localmente significativa (permutación+FDR) → ACUERDO inter-sistema (no es el test de obs de F1).
- (2) footprint de precip: composite multi-modelo (media de sistemas).
- (3) coef. de expansión U (SST), Z (precip; =V de la literatura, renombrado para no chocar con el
  viento V) del modo 1: media one-model-one-vote + envolvente
  INTER-SISTEMA (p10–p90). **Sin la curva observada** (el benchmark obs está en F1); rUZ mediano
  y nº de sistemas anotados.

Mismo lenguaje visual que F1 (`scripts/18_…`): rangos de color comunes, colorbars horizontales
compartidas, letras de panel, sin título embebido. Requiere `scripts/23_mca_expansion.py`.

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
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from sahelsst import config as C
from sahelsst.analysis import metrics as M
from sahelsst.plotting import maps as MP

BASINS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}
STIPPLE_MIN_SYSTEMS = 12                            # stippling: significant in at least this many


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--lead", type=int, default=1)
    ap.add_argument("--detrend", action="store_true")
    MP.add_output_args(ap, 300)
    args = ap.parse_args()

    cfg = C.load_config()
    suffix = "_detrend" if args.detrend else ""
    mdir = C.data_dir("interim", cfg) / "mca"
    foot = xr.open_dataset(mdir / f"mca_footprints{suffix}.nc").sel(mode=1)["precip_het"]
    exp = xr.open_dataset(mdir / f"mca_expansion{suffix}.nc")
    cells = set(str(c) for c in exp["cell"].values)
    met = list(csv.DictReader(open(C.data_dir("interim", cfg) / "metrics" / f"metrics{suffix}.csv")))
    scal = {r["cell"]: r for r in csv.DictReader(open(mdir / f"mca_scalars{suffix}.csv"))
            if r["mode"] == "1"}                       # scf/rUZ por celda (modo 1)
    sahel = cfg["regions"]["SAHEL"]["box"]
    sst_dom = cfg["regression_domains"]["sst"]
    pcp_dom = cfg["regression_domains"]["precip"]["box"]

    # gate-passers por cuenca al lead pedido (skill del índice SST)
    gate = {b: [r["system"] for r in met
                if r["basin"] == b and int(r["lead"]) == args.lead and r["acc_passes"] == "True"]
            for b in BASINS}

    # volcado de la fidelidad del COMPOSITE multi-modelo vs obs (fuente de los rangos del texto).
    # Mismo núcleo que la fidelidad por sistema (06_metrics.py): M.footprint_fidelity sobre la caja
    # SAHEL con w = cos(lat)·|Rg_obs|. Cubre los tres leads, no solo `--lead`.
    cdir = C.data_dir("interim", cfg) / "metrics"
    cdir.mkdir(parents=True, exist_ok=True)
    cpath = cdir / f"footprint_composite{suffix}.csv"
    with open(cpath, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["basin", "lead", "n_systems", "congruence", "pattern_corr"])
        for b in BASINS:
            for ld in (1, 2, 3):
                cl = [f"{r['system']}_{b}_lead{ld}" for r in met
                      if r["basin"] == b and int(r["lead"]) == ld and r["acc_passes"] == "True"]
                cl = [c for c in cl if c in cells]
                if not cl:
                    continue
                fid = M.footprint_fidelity(foot.sel(cell=f"obs_{b}"),
                                           foot.sel(cell=cl).mean("cell"), domain_box=sahel)
                w.writerow([b, ld, len(cl), repr(fid["congruence"]), repr(fid["pattern_corr"])])
    print(f"OK -> {cpath}")

    # extents SST recortados al aspect COMÚN de precip (igual que F1): alturas iguales, sin huecos
    aspect = (pcp_dom[1] - pcp_dom[0]) / (pcp_dom[3] - pcp_dom[2])
    sst_ext = {b: MP.crop_aspect(sst_dom[b], aspect) for b in BASINS}
    VMAX_S, VMAX_P = 1.0, 0.8                       # rangos COMUNES a las tres cuencas (= F1)

    fig = plt.figure(figsize=(18, 9))
    gs = fig.add_gridspec(4, 3, width_ratios=[1, 1, 0.8],
                          height_ratios=[1, 1, 1, 0.06], hspace=0.16, wspace=0.14)
    yrs = exp["year"].values
    m1 = m2 = None
    letters = "abcdefghi"
    for i, b in enumerate(BASINS):
        sysL = [s for s in gate[b] if f"{s}_{b}_lead{args.lead}" in cells]
        n = len(sysL)
        h_cells = [f"{s}_{b}_lead{args.lead}" for s in sysL]
        hds = xr.open_dataset(mdir / f"mca_sst_homog_{b}{suffix}.nc").sel(mode=1)
        sst_c = hds["sst_homog"].sel(cell=h_cells).mean("cell")     # one-model-one-vote
        sig_n = np.isfinite(hds["sst_homog_sig"].sel(cell=h_cells)).sum("cell")   # nº sist. signif.
        pcp_c = foot.sel(cell=h_cells).mean("cell")

        # (1) SST homogénea — composite, rango común −1..1
        ax1 = fig.add_subplot(gs[i, 0], projection=MP.PROJ)
        m1 = MP.plot_field(ax1, sst_c, kind="sst", vmax=VMAX_S)
        MP.stipple(ax1, sst_c.where(sig_n >= STIPPLE_MIN_SYSTEMS), size=6, step=2)   # acuerdo inter-sistema
        MP.region_box(ax1, cfg["regions"][b]["box"], ec=COL[b], lw=1.8, ls="--")
        MP.make_map_ax(ax1, extent=sst_ext[b], labels_bottom=(i == 2), label_size=11)
        MP.panel_label(ax1, letters[i * 3])
        ax1.text(-0.20, 0.5, b, transform=ax1.transAxes, rotation=90, va="center", ha="center",
                 color=COL[b], fontweight="bold", fontsize=16)

        # (2) footprint de precip — composite multi-modelo, rango común −0.8..0.8
        ax2 = fig.add_subplot(gs[i, 1], projection=MP.PROJ)
        m2 = MP.plot_field(ax2, pcp_c, kind="precip", vmax=VMAX_P)
        MP.region_box(ax2, sahel, ec="k", lw=1.6, ls="-")
        MP.make_map_ax(ax2, extent=pcp_dom, labels_bottom=(i == 2), labels_left=False, label_size=11)
        MP.panel_label(ax2, letters[i * 3 + 1])

        # (3) series U, V: media one-model-one-vote + envolvente p10–p90 (SIN obs)
        ax3 = fig.add_subplot(gs[i, 2])
        ax3.axhline(0, color="0.7", lw=0.6)
        ax3.grid(axis="x", color="0.85", lw=0.6, zorder=0)
        U = exp["u"].sel(cell=h_cells).values          # (system, year)
        V = exp["v"].sel(cell=h_cells).values
        ax3.fill_between(yrs, np.percentile(U, 10, 0), np.percentile(U, 90, 0),
                         color=COL[b], alpha=0.18, lw=0)
        ax3.fill_between(yrs, np.percentile(V, 10, 0), np.percentile(V, 90, 0),
                         color="0.5", alpha=0.16, lw=0)
        ax3.plot(yrs, U.mean(0), color=COL[b], lw=1.8, label="U (SST)")
        ax3.plot(yrs, V.mean(0), color="0.35", lw=1.6, ls="--", label="Z (rainfall)")
        ax3.set_xlim(yrs.min(), yrs.max())
        MP.panel_label(ax3, letters[i * 3 + 2])
        ruv = float(np.median([np.corrcoef(U[k], V[k])[0, 1] for k in range(n)]))
        scf = float(np.median([float(scal[c]["scf"]) for c in h_cells if c in scal]))
        ax3.text(0.97, 0.95, f"rUZ = {ruv:+.2f}  (median)\nSCF = {100*scf:.0f}%  (median)\n"
                 f"n = {n} systems", transform=ax3.transAxes, va="top", ha="right", fontsize=10.5,
                 bbox=dict(boxstyle="round", fc="white", ec="0.7", alpha=0.85))
        if i == 2:
            ax3.set_xlabel("year", fontsize=12)
            # leyenda COMPARTIDA fuera, debajo del panel (i); U en color NEUTRO (no es de una cuenca)
            ax3.legend(handles=[
                Line2D([], [], color="0.25", lw=1.8, label="U (SST), system mean"),
                Line2D([], [], color="0.35", lw=1.6, ls="--", label="Z (rainfall), system mean"),
                Patch(fc="0.6", alpha=0.3, label="inter-system p10–p90")],
                fontsize=10, loc="upper center", bbox_to_anchor=(0.5, -0.30), ncol=1,
                framealpha=0.9)
        ax3.tick_params(labelsize=11, labelbottom=(i == 2))

    # barras de color HORIZONTALES compartidas (igual que F1)
    cax1 = fig.add_subplot(gs[3, 0]); cax2 = fig.add_subplot(gs[3, 1])
    for cax in (cax1, cax2):
        p = cax.get_position(); cax.set_position([p.x0, p.y0 - 0.03, p.width, p.height])
    cb1 = fig.colorbar(m1, cax=cax1, orientation="horizontal", ticks=[-1, -0.5, 0, 0.5, 1])
    cb1.set_label("SST anomaly  (°C per σ of U)", fontsize=12)
    cb1.ax.tick_params(labelsize=11)
    cb2 = fig.colorbar(m2, cax=cax2, orientation="horizontal", ticks=[-0.8, -0.4, 0, 0.4, 0.8])
    cb2.set_label("rainfall anomaly  (normalised, per σ of U)", fontsize=12)
    cb2.ax.tick_params(labelsize=11)

    out = MP.figure_dir(args) / f"fig4_system_teleconnections_L{args.lead}{suffix}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=args.dpi, bbox_inches="tight")
    print(f"OK -> {out}  (gate-passers: " +
          ", ".join(f"{b}={len(gate[b])}" for b in BASINS) + ")")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
