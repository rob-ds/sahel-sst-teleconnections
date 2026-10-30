#!/usr/bin/env python
"""S3 (supplementary to F5) — PRECIP footprint per SYSTEM: 16 systems × 3 basins matrix (lead).

Companion of `31_figS3_systems_sst.py` (S2): one row per system, one column per basin, individual
precip footprint (precip regressed on the system's U), at the representative lead. **No stippling**
(consistent with F2/F5: footprint significance is at the mode/pattern level —SCF/rUV, congruence/
bootstrap—, not point by point; at n=24 the derivative is noisy). Colour range common to
F2/F5 (±0.8).

Usage:  conda run -n sahelsst python scripts/32_figS3_systems_precip.py --lead 1
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import xarray as xr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from sahelsst import config as C
from sahelsst import systems as SY
from sahelsst.analysis import screening as SC
from sahelsst.plotting import maps as MP

BASINS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}
SNUM = {1: "S3", 2: "S6", 3: "S9"}    # no. of supplementary per lead (precip)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--lead", type=int, default=1)
    ap.add_argument("--detrend", action="store_true")
    MP.add_output_args(ap, 300)
    args = ap.parse_args()

    cfg = C.load_config()
    suffix = "_detrend" if args.detrend else ""
    mdir = C.data_dir("interim", cfg) / "mca"
    # Table 1 names and Table 1 order (same helper as F6/S11-S12): internal ids never
    # reach a manuscript figure, and the row order matches every other system-by-row figure.
    systems = SY.order_systems(SC.list_systems(cfg))
    sahel = cfg["regions"]["SAHEL"]["box"]
    pcp_dom = cfg["regression_domains"]["precip"]["box"]
    VMAX = 0.8
    foot = xr.open_dataset(mdir / f"mca_footprints{suffix}.nc").sel(mode=1)["precip_het"]

    n = len(systems)
    fig = plt.figure(figsize=(8.9, 0.85 * n + 1.3))
    gs = fig.add_gridspec(n + 1, 3, height_ratios=[1] * n + [0.5],
                          left=0.255, right=0.99, top=0.97, bottom=0.04, hspace=0.12, wspace=0.06)
    m = None
    for i, s in enumerate(systems):
        for j, b in enumerate(BASINS):
            ax = fig.add_subplot(gs[i, j], projection=MP.PROJ)
            cell = f"{s}_{b}_lead{args.lead}"
            m = MP.plot_field(ax, foot.sel(cell=cell), kind="precip", vmax=VMAX)
            MP.region_box(ax, sahel, ec="k", lw=0.8, ls="-")
            MP.make_map_ax(ax, extent=pcp_dom, gridlines=False, coast_lw=0.4)
            if i == 0:
                ax.set_title(b, fontsize=12, color=COL[b], fontweight="bold", pad=5)
            if j == 0:
                ax.text(-0.05, 0.5, SY.display_name(s), transform=ax.transAxes,
                        va="center", ha="right", fontsize=7.5)

    cax = fig.add_subplot(gs[n, :])
    p = cax.get_position(); w = p.width * 0.5
    cax.set_position([p.x0 + (p.width - w) / 2, p.y0 + p.height * 0.2, w, p.height * 0.5])
    cb = fig.colorbar(m, cax=cax, orientation="horizontal", ticks=[-0.8, -0.4, 0, 0.4, 0.8])
    cb.set_label("rainfall anomaly  (normalised, per σ of U);  black box = Sahel target", fontsize=10)
    cb.ax.tick_params(labelsize=9)

    out = MP.figure_dir(args) / f"fig{SNUM[args.lead]}_systems_precip_L{args.lead}{suffix}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=args.dpi, bbox_inches="tight")
    print(f"OK -> {out}  ({n} systems × 3 basins, lead {args.lead})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
