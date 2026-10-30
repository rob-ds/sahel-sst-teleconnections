#!/usr/bin/env python
"""Share of the MCA SST domain stippled in the composite SST panels of the system teleconnections.

Reproduces the stippling mask of `scripts/17_fig5_footprint.py` without touching its outputs:
gate-passing systems at the requested lead, a point is stippled when its regression is locally
significant (permutation test with FDR control) in at least `STIPPLE_MIN_SYSTEMS` of them. The
threshold is imported from that script, so the two cannot disagree.

The denominator is the ocean points of the MCA SST domain (`regions.<basin>`, sub-boxes excluded
for MED) by the OBSERVED mask: the points where the OISST homogeneous map is defined. The composite
is not a usable mask because the systems' land masks differ widely. Over the Mediterranean some
systems define SST on land while others keep few points, so `median_systems_with_data` reports how
many systems can count towards the threshold at all, and `fraction_points_all_systems_have_data`
restricts the share to points where every system is defined. The figure thins the dots with
`step=2` when drawing; `fraction_as_drawn` applies that thinning. `fraction_panel_domain` gives
the same share over the ocean of the whole regression domain, which is what the map shows around
the box.

Output: data/interim/metrics/stippling_fraction.csv

Usage:
    python scripts/sst_stippling_fraction.py            # lead 1, as in the manuscript
    python scripts/sst_stippling_fraction.py --lead 2
"""
from __future__ import annotations

import argparse
import csv
import importlib
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import xarray as xr

from sahelsst import config as C
from sahelsst.analysis import screening as SC

BASINS = ("PAC", "ATL", "MED")
STEP = 2                                    # `MP.stipple(..., step=2)` in the emitting script


def build_rows(cfg, lead: int = 1) -> list[dict]:
    """One row per basin at `lead`; writes nothing."""
    threshold = importlib.import_module("17_fig5_footprint").STIPPLE_MIN_SYSTEMS
    idir = C.data_dir("interim", cfg)
    met = list(csv.DictReader(open(idir / "metrics" / "metrics.csv")))
    cells = {str(c) for c in xr.open_dataset(idir / "mca" / "mca_expansion.nc")["cell"].values}

    rows = []
    for b in BASINS:
        gate = [r["system"] for r in met
                if r["basin"] == b and int(r["lead"]) == lead and r["acc_passes"] == "True"]
        h_cells = [f"{s}_{b}_lead{lead}" for s in gate if f"{s}_{b}_lead{lead}" in cells]
        hds = xr.open_dataset(idir / "mca" / f"mca_sst_homog_{b}.nc").sel(mode=1)
        comp = hds["sst_homog"].sel(cell=h_cells).mean("cell")
        sig_all = hds["sst_homog_sig"].sel(cell=h_cells)
        sig_n = np.isfinite(sig_all).sum("cell")
        has_data = np.isfinite(hds["sst_homog"].sel(cell=h_cells)).all("cell")

        n_data = np.isfinite(hds["sst_homog"].sel(cell=h_cells)).sum("cell")
        obs_ocean = np.isfinite(hds["sst_homog"].sel(cell=f"obs_{b}"))

        domain = SC.crop_basin(xr.ones_like(comp), SC.basin_spec(cfg, b))
        in_dom = np.isfinite(domain.reindex_like(comp)).transpose(*comp.dims)
        ocean = in_dom & obs_ocean
        passed = sig_n >= threshold
        stip = passed & ocean

        a = stip.transpose("lat", "lon").values
        o = ocean.transpose("lat", "lon").values
        sub = np.zeros_like(o); sub[::STEP, ::STEP] = True
        per_sys = (np.isfinite(sig_all) & ocean).sum(("lat", "lon")) / int(ocean.sum())
        defined = (np.isfinite(hds["sst_homog"].sel(cell=h_cells)) & ocean).sum(("lat", "lon"))

        rows.append(dict(
            basin=b, lead=lead, n_systems=len(h_cells), min_systems=threshold,
            n_ocean_points=int(o.sum()), n_stippled=int(a.sum()),
            fraction_stippled=float(a.sum() / o.sum()),
            fraction_as_drawn=float((a & sub).sum() / (o & sub).sum()),
            n_points_all_systems_have_data=int((ocean & has_data).sum()),
            fraction_points_all_systems_have_data=float((stip & has_data).sum()
                                                        / (ocean & has_data).sum()),
            fraction_panel_domain=float((passed & obs_ocean).sum() / obs_ocean.sum()),
            n_stippled_off_obs_ocean=int((passed & in_dom & ~obs_ocean).sum()),
            median_systems_with_data=float(n_data.where(ocean).median()),
            median_systems_significant=float(sig_n.where(ocean).median()),
            median_single_system_fraction=float(per_sys.median()),
            min_single_system_fraction=float(per_sys.min()),
            max_single_system_fraction=float(per_sys.max()),
            min_system_points_on_obs_ocean=int(defined.min()),
        ))
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--lead", type=int, default=1)
    args = ap.parse_args()
    cfg = C.load_config()
    rows = build_rows(cfg, args.lead)
    idir = C.data_dir("interim", cfg)
    out = idir / "metrics" / f"stippling_fraction{'' if args.lead == 1 else f'_L{args.lead}'}.csv"
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        for r in rows:
            w.writerow({k: repr(v) if isinstance(v, float) else v for k, v in r.items()})
    print(f"OK -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
