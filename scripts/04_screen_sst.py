#!/usr/bin/env python
"""SST skill screening (D-10) over the systems × basins × leads cube.

Reads the neutral `processed`, applies the field-significance gate of the point-wise ACC
PER BASIN (D-13, no AND), reports the continuous scalar skill (area index) for the
fidelity↔ACC scatter, and persists:
  - data/interim/screening/sst_screening{,_nodetrend}.csv   (flat table, one row per combo)
  - data/interim/screening/sst_masks{,_nodetrend}.nc        (FDR mask per combo, for S1)

D-16 (revised 2026-06-17, operational predictability): the **PRIMARY is full signal**
(unfiltered, no detrend) — the interannual high-pass is discarded (acausal) and linear
detrending becomes an **attribution supplement**. By default the primary is run; `--detrend`
runs the supplement. `--quick` reduces the surrogates for a test.

Usage:
    python scripts/04_screen_sst.py                 # PRIMARY (full signal, 1000 surrogates)
    python scripts/04_screen_sst.py --detrend       # attribution supplement (detrend ON)
    python scripts/04_screen_sst.py --quick         # 200 surrogates, quick test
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


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--detrend", dest="detrend", action="store_true", default=False,
                    help="attribution supplement (detrend ON); primary = full signal")
    ap.add_argument("--n-surrogates", type=int, default=1000)
    ap.add_argument("--quick", action="store_true", help="200 surrogates (test)")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--systems", nargs="*", default=None, help="subset of systems")
    args = ap.parse_args()

    cfg = C.load_config()
    n_surr = 200 if args.quick else args.n_surrogates
    suffix = "_detrend" if args.detrend else ""    # primary (full signal) = no suffix

    out_dir = C.data_dir("interim", cfg) / "screening"
    out_dir.mkdir(parents=True, exist_ok=True)
    csv_path = out_dir / f"sst_screening{suffix}.csv"
    nc_path = out_dir / f"sst_masks{suffix}.nc"

    systems = args.systems or SC.list_systems(cfg)
    print(f"SST screening D-10 | detrend={args.detrend} | surrogates={n_surr} | "
          f"{len(systems)} systems × 3 basins × {len(cfg['forecast']['analysis_leads'])} leads")

    def progress(rec: SC.ScreenRecord) -> None:
        flag = "PASS" if rec.passes else "  - "
        print(f"  {flag} {rec.system:<16} {rec.basin:<6} L{rec.lead} "
              f"frac={rec.significant_fraction:5.2f} p={rec.field_pvalue:5.3f} "
              f"ACC_idx={rec.acc_index:+.2f} MSSS={rec.msss_index:+.2f}")

    records, masks = SC.screen_all(
        cfg, systems=systems, detrend=args.detrend,
        n_surrogates=n_surr, seed=args.seed, progress=progress,
    )

    fields = list(records[0].row().keys())
    with open(csv_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for r in records:
            w.writerow(r.row())

    xr.Dataset(masks).to_netcdf(nc_path)

    n_pass = sum(r.passes for r in records)
    print(f"\nSummary: {n_pass}/{len(records)} combinations pass the per-basin gate.")
    print(f"  table  -> {csv_path}")
    print(f"  masks  -> {nc_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
