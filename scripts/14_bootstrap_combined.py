#!/usr/bin/env python
"""Bootstrap of the COMBINED mechanism metric (large scale + local) with shared resampling.

Per cell (system, basin, lead) resamples the years ONCE and computes both signatures on the
same U → mean and minimum per replicate (`mechanism.bootstrap_mechanism_combined`). Gives the
95% CI and crosses_zero of **large, local, mean and minimum** on their OWN distribution (not the
proxy "some signature crosses 0").
Allows (a) marking the exact CI of the headline in F6 and (b) comparing robustness of mean vs
minimum.

Output: data/interim/metrics/mechanism_boot_combined{,_detrend}.csv. Only cells evaluable in BOTH
signatures (ncep_s2 ATL/MED out: large-scale uvq850 needs q850). `--n-boot` (def. 1000), `--quick`.

Usage:
    python scripts/14_bootstrap_combined.py              # 1000 replicates (default since 2026-09-14)
    python scripts/14_bootstrap_combined.py --detrend
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np

from sahelsst import config as C
from sahelsst.analysis import screening as SC
from sahelsst.analysis import mca_teleconnection as MT
from sahelsst.analysis import mechanism as ME

BASINS = ("PAC", "ATL", "MED")
KEYS = ("large", "local", "mean", "min")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--detrend", action="store_true")
    ap.add_argument("--n-boot", type=int, default=1000)
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--systems", nargs="*", default=None)
    args = ap.parse_args()

    cfg = C.load_config()
    nboot = 200 if args.quick else args.n_boot
    suffix = "_detrend" if args.detrend else ""
    out_dir = C.data_dir("interim", cfg) / "metrics"; out_dir.mkdir(parents=True, exist_ok=True)
    systems = args.systems or SC.list_systems(cfg)
    leads = tuple(cfg["forecast"]["analysis_leads"])
    sst_obs = SC.load_obs_sst(cfg); pcp_obs = MT.load_obs_precip(cfg)
    print(f"Combined bootstrap | detrend={args.detrend} | nboot={nboot} | "
          f"{len(systems)}×{len(BASINS)}×{len(leads)} cells")

    rows = []
    for system in systems:
        for lead in leads:
            for basin in BASINS:
                if (ME.missing_vars(system, lead, basin, cfg, local=False)
                        or ME.missing_vars(system, lead, basin, cfg, local=True)):
                    continue
                b = ME.bootstrap_mechanism_combined(system, basin, lead, cfg=cfg, sst_obs=sst_obs,
                                                    precip_obs=pcp_obs, detrend=args.detrend,
                                                    n_boot=nboot, seed=args.seed)
                row = dict(system=system, basin=basin, lead=lead)
                for k in KEYS:
                    lo, md, hi = np.nanpercentile(b[k], [2.5, 50, 97.5])
                    row[f"{k}_lo"] = lo; row[f"{k}_med"] = md; row[f"{k}_hi"] = hi
                    row[f"{k}_crosses_zero"] = int(lo < 0 < hi)
                rows.append(row)
        print(f"  {system:<16} done")

    csv_path = out_dir / f"mechanism_boot_combined{suffix}.csv"
    with open(csv_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    print(f"OK: {len(rows)} cells -> {csv_path}")
    for basin in BASINS:
        sub = [r for r in rows if r["basin"] == basin]
        for k in ("mean", "min"):
            sig = sum(1 for r in sub if ME.is_robust(r[f"{k}_lo"]))
            print(f"  {basin:4s} {k:5s}: {sig}/{len(sub)} robust (95% CI lower bound > 0)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
