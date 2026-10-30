#!/usr/bin/env python
"""SST↔precip teleconnection MCA over the cube (D-12 option A, Step A).

For each cell — OBS (one per basin, no lead) and systems (system × basin × lead) — builds
its own MCA (option A) and persists:
  - data/interim/mca/mca_scalars{,_detrend}.csv   : scalars per cell and mode (1,2):
      SCF, rUV (=corr U,V → M2), sign, trend_corr_u/v (D-16 safeguard).
  - data/interim/mca/mca_footprints{,_detrend}.nc : precip footprint (beacon, M1) on a common
      SAHEL grid — `precip_het` and `precip_het_sig` indexed by `cell` and `mode`.

PRIMARY = full signal (D-16 rev. 2026-06-17); `--detrend` runs the attribution supplement.

Usage:
    python scripts/05_run_mca.py                 # PRIMARY (full signal)
    python scripts/05_run_mca.py --detrend       # attribution supplement
    python scripts/05_run_mca.py --quick         # 200 permutations (test)
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import xarray as xr

from sahelsst import config as C
from sahelsst.analysis import screening as SC
from sahelsst.analysis import mca_teleconnection as MT


def _scalar_rows(cell, label: str) -> list[dict]:
    rows = []
    for mi, m in enumerate(MT.MODES):
        rows.append(dict(
            cell=label, system=cell.system, basin=cell.basin, lead=cell.lead,
            detrend=cell.detrend, mode=m,
            scf=float(cell.scf[mi]), r_uv=float(cell.r_uv[mi]), sign=float(cell.sign[mi]),
            trend_corr_u=float(cell.trend_corr_u[mi]),
            trend_corr_v=float(cell.trend_corr_v[mi]),
        ))
    return rows


def _footprint_da(cell, label: str) -> xr.Dataset:
    """precip_het and precip_het_sig (mode, lat, lon) with coord `cell` (common W. Africa grid)."""
    fp = cell.precip_het.expand_dims(cell=[label])
    fps = cell.precip_het_sig.expand_dims(cell=[label])
    return xr.Dataset({"precip_het": fp, "precip_het_sig": fps})


def _sst_da(cell, label: str) -> xr.Dataset:
    """sst_homog and sst_homog_sig (mode, lat, lon) with coord `cell` (basin domain grid)."""
    sh = cell.sst_homog.expand_dims(cell=[label])
    shs = cell.sst_homog_sig.expand_dims(cell=[label])
    return xr.Dataset({"sst_homog": sh, "sst_homog_sig": shs})


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--detrend", action="store_true", default=False,
                    help="attribution supplement (detrend ON); primary = full signal")
    ap.add_argument("--n-permutations", type=int, default=1000)
    ap.add_argument("--quick", action="store_true", help="200 permutations (test)")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--systems", nargs="*", default=None)
    args = ap.parse_args()

    cfg = C.load_config()
    nperm = 200 if args.quick else args.n_permutations
    suffix = "_detrend" if args.detrend else ""
    out_dir = C.data_dir("interim", cfg) / "mca"
    out_dir.mkdir(parents=True, exist_ok=True)

    systems = args.systems or SC.list_systems(cfg)
    leads = tuple(cfg["forecast"]["analysis_leads"])
    basins = SC.BASINS

    # OBS and precip are loaded once (lead-independent for obs)
    sst_obs = SC.load_obs_sst(cfg)
    pcp_obs = MT.load_obs_precip(cfg)

    print(f"MCA Step A | detrend={args.detrend} | perms={nperm} | "
          f"obs×{len(basins)} + {len(systems)}×{len(basins)}×{len(leads)} cells")

    rows: list[dict] = []
    fps: list[xr.Dataset] = []
    ssts: dict[str, list[xr.Dataset]] = {b: [] for b in basins}   # SST per basin (different grids)

    def _collect(cell, label):
        rows.extend(_scalar_rows(cell, label))
        fps.append(_footprint_da(cell, label))
        ssts[cell.basin].append(_sst_da(cell, label))

    # --- OBS: one cell per basin (no lead) ---
    for basin in basins:
        cell = MT.mca_cell("obs", basin, 0, cfg=cfg, sst_obs=sst_obs, precip_obs=pcp_obs,
                           detrend=args.detrend, n_permutations=nperm, seed=args.seed)
        _collect(cell, f"obs_{basin}")
        print(f"  OBS {basin:<6} SCF1={cell.scf[0]:.2f} rUV1={cell.r_uv[0]:+.2f} "
              f"trU1={cell.trend_corr_u[0]:+.2f}")

    # --- Systems: full cube ---
    for system in systems:
        for lead in leads:
            for basin in basins:
                cell = MT.mca_cell(system, basin, lead, cfg=cfg,
                                   detrend=args.detrend, n_permutations=nperm, seed=args.seed)
                _collect(cell, f"{system}_{basin}_lead{lead}")
        print(f"  {system:<16} done")

    # --- persist ---
    csv_path = out_dir / f"mca_scalars{suffix}.csv"
    with open(csv_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)

    nc_path = out_dir / f"mca_footprints{suffix}.nc"
    xr.concat(fps, dim="cell").to_netcdf(nc_path)

    sst_paths = []
    for basin in basins:
        p = out_dir / f"mca_sst_homog_{basin}{suffix}.nc"
        xr.concat(ssts[basin], dim="cell").to_netcdf(p)
        sst_paths.append(p)

    print(f"\nOK: {len(rows)//len(MT.MODES)} cells.")
    print(f"  scalars   -> {csv_path}")
    print(f"  footprints-> {nc_path}")
    for p in sst_paths:
        print(f"  sst_homog -> {p}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
