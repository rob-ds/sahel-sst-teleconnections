#!/usr/bin/env python
"""F5 (manuscrito) — footprint de precip destilado: obs vs composite multi-modelo vs diferencia.

La fidelidad de M1 reducida a la variable común (lluvia): por cuenca (fila), el footprint del modo 1
(regresión heterogénea de precip sobre U) para OBS | composite multi-modelo (sistemas que pasan el
gate de skill SST a lead `--lead`) | diferencia. Congruencia ponderada obs↔composite anotada.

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
from sahelsst.analysis import metrics as M
from sahelsst.plotting import maps as MP

BASINS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}


def _congr(obs, comp):
    o = obs.transpose("lat", "lon"); c = comp.transpose("lat", "lon")
    lat = np.broadcast_to(o.lat.values[:, None], o.shape)
    m = np.isfinite(o.values) & np.isfinite(c.values)
    po, pc, w = o.values[m], c.values[m], (np.cos(np.deg2rad(lat)) * np.abs(o.values))[m]
    return M.weighted_congruence(po, pc, w)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--lead", type=int, default=1)
    ap.add_argument("--detrend", action="store_true")
    ap.add_argument("--with-diff", action="store_true",
                    help="añade la columna de diferencia (versión suplementaria)")
    args = ap.parse_args()

    cfg = C.load_config()
    suffix = "_detrend" if args.detrend else ""
    mdir = C.data_dir("interim", cfg)
    fp = xr.open_dataset(mdir / "mca" / f"mca_footprints{suffix}.nc").sel(mode=1)
    het = fp["precip_het"]; sig = fp["precip_het_sig"]
    cells = set(str(c) for c in het["cell"].values)
    met = list(csv.DictReader(open(mdir / "metrics" / f"metrics{suffix}.csv")))
    sahel = cfg["regions"]["SAHEL"]["box"]

    # gate-passers por cuenca al lead pedido
    gate = {b: [r["system"] for r in met
                if r["basin"] == b and int(r["lead"]) == args.lead and r["acc_passes"] == "True"]
            for b in BASINS}

    data = {}
    for b in BASINS:
        obs = het.sel(cell=f"obs_{b}")
        sigb = sig.sel(cell=f"obs_{b}")
        comp_cells = [f"{s}_{b}_lead{args.lead}" for s in gate[b]
                      if f"{s}_{b}_lead{args.lead}" in cells]
        comp = het.sel(cell=comp_cells).mean("cell") if comp_cells else obs * np.nan
        data[b] = dict(obs=obs, sig=sigb, comp=comp, diff=comp - obs,
                       n=len(comp_cells), cg=_congr(obs, comp) if comp_cells else np.nan)

    panels = [("obs (ERA5/GPCC)", "obs"), ("composite multi-modelo", "comp")]
    if args.with_diff:
        panels.append(("diferencia (comp − obs)", "diff"))
    ncol = len(panels)
    fig, axes = plt.subplots(3, ncol, figsize=(4.3 * ncol, 10),
                             subplot_kw={"projection": MP.PROJ}, squeeze=False)
    for i, b in enumerate(BASINS):
        d = data[b]
        vmax = max(float(np.nanmax(np.abs(d["obs"].values))),
                   float(np.nanmax(np.abs(d["comp"].values))) if d["n"] else 0) or 1.0
        for j, (title, key) in enumerate(panels):
            ax = axes[i, j]
            vm = vmax if key != "diff" else vmax * 0.7
            m = MP.plot_field(ax, d[key], kind="precip", vmax=vm)
            MP.region_box(ax, sahel, ec="k", lw=1.4, ls="-")
            MP.make_map_ax(ax, extent=cfg["regression_domains"]["precip"]["box"],
                           labels_left=(j == 0), labels_bottom=(i == 2))
            if i == 0:
                ax.set_title(title, fontsize=10)
            if j == 0:
                ax.text(-0.12, 0.5, b, transform=ax.transAxes, rotation=90, va="center",
                        ha="center", color=COL[b], fontweight="bold", fontsize=12)
            if key == "comp":
                ax.text(0.5, -0.08, f"congr = {d['cg']:+.2f}  (n={d['n']})",
                        transform=ax.transAxes, ha="center", va="top", fontsize=8.5)
        cb = fig.colorbar(m, ax=list(axes[i, :]), orientation="vertical", fraction=0.012, pad=0.01)
        cb.set_label("precip modo 1 (z / σU)", size=8); cb.ax.tick_params(labelsize=7)
        MP.fmt_cbar(cb, decimals=1)

    filt = "detrend" if args.detrend else "señal completa"
    fig.suptitle(f"F5 — footprint de precip (modo 1): obs vs composite multi-modelo — "
                 f"lead {args.lead}, {filt}", fontsize=12)
    dtag = "_diff" if args.with_diff else ""
    out = C.repo_root() / "figures" / "diagnostic" / f"fig5_footprint_L{args.lead}{dtag}{suffix}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=130, bbox_inches="tight")
    print(f"OK -> {out}  (gate-passers: " +
          ", ".join(f"{b}={data[b]['n']}" for b in BASINS) + ")")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
