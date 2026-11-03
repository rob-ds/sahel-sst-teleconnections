#!/usr/bin/env python
"""Diagnostic beacon: precip footprint (M1) OBS vs one system, 3 basins (MCA Step A).

Draws the regression map of Sahel precip on U (mode 1) — the "beacon" — for OBS (row 1) and
one system/lead (row 2), in the three basins (columns), with significance stippling. Used to
validate Step A by eye and set the style. Diagnostic → figures/diagnostic/.

Usage:
    python scripts/extra/diag_beacon.py                       # ecmwf_s51 lead1, full signal
    python scripts/extra/diag_beacon.py --system norcpm1 --lead 1
    python scripts/extra/diag_beacon.py --detrend            # uses the attribution supplement
    python scripts/extra/diag_beacon.py --mode 2
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import xarray as xr

from sahelsst import config as C
from sahelsst.plotting import maps as MP

BASINS = ("PAC", "ATL", "MED")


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

    sahel_box = cfg["regions"]["SAHEL"]["box"]                 # MCA precip box (dashed)
    extent = cfg["regression_domains"]["precip"]["box"]        # West Africa domain

    rows = [("obs", lambda b: f"obs_{b}"),
            (f"{args.system} L{args.lead}", lambda b: f"{args.system}_{b}_lead{args.lead}")]

    # scale common to the whole figure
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
                       label="precip regression on U (std precip / std U)")
    filt = "detrend (attribution)" if args.detrend else "full signal (primary)"
    fig.suptitle(f"Beacon (precip footprint, mode {args.mode}) — OBS vs {args.system} "
                 f"lead {args.lead} — {filt}", fontsize=12)

    out = C.repo_root() / "figures" / "diagnostic" / \
        f"beacon_{args.system}_L{args.lead}_m{args.mode}{suffix}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=130, bbox_inches="tight")
    print("OK ->", out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
