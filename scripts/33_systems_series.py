#!/usr/bin/env python
"""S4 (supplementary to F5) — expansion series U,Z per SYSTEM: 16 systems × 3 basins matrix.

Third companion of `31_systems_sst.py` and `32_systems_precip.py` (S2, S3): one row per system, one column per basin, the
series of the expansion coef. U (SST) and Z (precip; =V in the literature, renamed to avoid clashing
with the wind V) of mode 1 of THAT system, with the **obs
overlaid** (black) as benchmark. Cells that **do not pass the SST skill gate** (at the lead) have
a grey background. Representative lead.

Usage:  conda run -n sahelsst python scripts/33_systems_series.py --lead 1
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
from sahelsst import systems as SY
from sahelsst.analysis import screening as SC

BASINS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}
SNUM = {1: "S4", 2: "S7", 3: "S10"}    # no. of supplementary per lead (series)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--lead", type=int, default=1)
    ap.add_argument("--detrend", action="store_true")
    MP.add_output_args(ap, 300)
    args = ap.parse_args()

    cfg = C.load_config()
    suffix = "_detrend" if args.detrend else ""
    mdir = C.data_dir("interim", cfg) / "mca"
    exp = xr.open_dataset(mdir / f"mca_expansion{suffix}.nc")
    cells = set(str(c) for c in exp["cell"].values)
    yrs = exp["year"].values
    # Table 1 names and Table 1 order (same helper as F6/S11-S12): internal ids never
    # reach a manuscript figure, and the row order matches every other system-by-row figure.
    systems = SY.order_systems(SC.list_systems(cfg))
    met = list(csv.DictReader(open(C.data_dir("interim", cfg) / "metrics" / f"metrics{suffix}.csv")))
    passes = {(r["system"], r["basin"], int(r["lead"])): (r["acc_passes"] == "True") for r in met}

    n = len(systems)
    fig = plt.figure(figsize=(9.6, 0.78 * n + 1.4))
    gs = fig.add_gridspec(n + 1, 3, height_ratios=[1] * n + [0.4],
                          left=0.21, right=0.99, top=0.975, bottom=0.05, hspace=0.18, wspace=0.10)
    for i, s in enumerate(systems):
        for j, b in enumerate(BASINS):
            ax = fig.add_subplot(gs[i, j])
            cell = f"{s}_{b}_lead{args.lead}"
            gated = passes.get((s, b, args.lead), False)
            if not gated:
                ax.set_facecolor("0.92")                  # grey = does not pass gate
            ax.axhline(0, color="0.7", lw=0.4)
            uo = exp["u"].sel(cell=f"obs_{b}").values
            vo = exp["v"].sel(cell=f"obs_{b}").values
            # colour = source (basin = system, black = obs); style = variable (solid U, dashed Z)
            if cell in cells:
                us = exp["u"].sel(cell=cell).values
                vs = exp["v"].sel(cell=cell).values
                ax.plot(yrs, us, color=COL[b], lw=1.3)
                ax.plot(yrs, vs, color=COL[b], lw=1.0, ls="--")
                # temporal system↔obs fidelity: predictor (rU) and response (rZ), on one line
                ru = float(np.corrcoef(us, uo)[0, 1])
                rv = float(np.corrcoef(vs, vo)[0, 1])
                ax.text(0.985, 0.03, f"rU {ru:+.2f}   rZ {rv:+.2f}", transform=ax.transAxes,
                        va="bottom", ha="right", fontsize=5.5, color="0.15")
            ax.plot(yrs, uo, color="k", lw=0.9)
            ax.plot(yrs, vo, color="k", lw=0.8, ls="--")
            ax.set_xlim(yrs.min(), yrs.max()); ax.set_ylim(-3, 3)
            ax.set_yticks([-2, 0, 2]); ax.set_xticks([1995, 2005, 2015])
            ax.tick_params(labelsize=6, labelbottom=(i == n - 1), labelleft=(j == 0))
            ax.grid(axis="x", color="0.9", lw=0.4)
            if i == 0:
                ax.set_title(b, fontsize=12, color=COL[b], fontweight="bold", pad=5)
            if j == 0:
                ax.text(-0.16, 0.5, SY.display_name(s), transform=ax.transAxes,
                        va="center", ha="right", fontsize=7)

    # shared legend below
    lax = fig.add_subplot(gs[n, :]); lax.axis("off")
    # factorised legend: style = variable (solid/dashed), colour = source (basin/black)
    handles = [Line2D([], [], color="0.35", lw=1.6, ls="-", label="U (SST)"),
               Line2D([], [], color="0.35", lw=1.6, ls="--", label="Z (rainfall)"),
               Line2D([], [], color=COL["ATL"], lw=2.4, ls="-", label="system (basin colour)"),
               Line2D([], [], color="k", lw=2.0, ls="-", label="observed (black)"),
               plt.Rectangle((0, 0), 1, 1, fc="0.92", ec="0.6", label="fails SST gate")]
    lax.legend(handles=handles, loc="center", ncol=5, fontsize=9, frameon=False)

    out = MP.figure_dir(args) / f"fig{SNUM[args.lead]}_systems_series_L{args.lead}{suffix}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=args.dpi, bbox_inches="tight")
    print(f"OK -> {out}  ({n} systems × 3 basins, lead {args.lead})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
