#!/usr/bin/env python
"""Step B — mechanistic M1: obs(ERA5)↔system circulation congruence per cell.

Per cell (system, basin, lead) regresses the derived fields of the pre-registered sector
(config.teleconnection_metrics.mechanism_sectors) on U of mode 1 (option A) and compares with
obs (ERA5) by weighted congruence (sign+amplitude) and pattern corr (structure).

Fields: PAC χ200+divergent wind+mslp; ATL moisture flux 850+mslp; MED vq850+q850+mslp.
χ200/divergent wind are derived with `windspharm` on the global field and cropped to the sector.

Output: data/interim/metrics/mechanism{,_detrend}.csv (one row per cell; columns per field
{field}_congr/{field}_pcorr + aggregates mech_congruence/mech_pcorr). Obs per basin is
precomputed once and reused. PRIMARY = full signal; `--detrend` = attribution supplement.
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from sahelsst import config as C
from sahelsst.analysis import screening as SC
from sahelsst.analysis import mca_teleconnection as MT
from sahelsst.analysis import mechanism as ME

BASINS = ("PAC", "ATL", "MED")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--detrend", action="store_true")
    ap.add_argument("--local", action="store_true",
                    help="LOCAL response mechanism (mechanism_sectors_local), not large scale")
    ap.add_argument("--systems", nargs="*", default=None)
    args = ap.parse_args()

    cfg = C.load_config()
    scale = "_local" if args.local else ""
    suffix = "_detrend" if args.detrend else ""
    out_dir = C.data_dir("interim", cfg) / "metrics"
    out_dir.mkdir(parents=True, exist_ok=True)

    systems = args.systems or SC.list_systems(cfg)
    leads = tuple(cfg["forecast"]["analysis_leads"])
    sst_obs = SC.load_obs_sst(cfg); pcp_obs = MT.load_obs_precip(cfg)
    print(f"M1-mechanism | scale={'local' if args.local else 'large scale'} | "
          f"detrend={args.detrend} | {len(systems)}×{len(BASINS)}×{len(leads)} cells")

    # obs patterns per basin (independent of system/lead) — precompute once
    obs_pats = {b: ME.source_patterns("obs", b, leads[0], cfg=cfg, sst_da=sst_obs,
                                      precip_da=pcp_obs, detrend=args.detrend, local=args.local)
                for b in BASINS}
    print("  obs (ERA5) precomputed per basin")

    rows = []
    skipped = []
    for system in systems:
        for lead in leads:
            for basin in BASINS:
                miss = ME.missing_vars(system, lead, basin, cfg, local=args.local)
                if miss:
                    skipped.append((system, basin, lead, ",".join(miss)))
                    continue
                rows.append(ME.mechanism_cell(system, basin, lead, cfg=cfg,
                                              sst_obs=sst_obs, precip_obs=pcp_obs,
                                              detrend=args.detrend, obs_pats=obs_pats[basin],
                                              local=args.local))
        print(f"  {system:<16} done")
    for s, b, l, m in skipped:
        print(f"  [not evaluable] {s} {b} L{l}: missing {m}")

    # columns = union of all keys (basins with different fields)
    cols = []
    for r in rows:
        for k in r:
            if k not in cols:
                cols.append(k)
    csv_path = out_dir / f"mechanism{scale}{suffix}.csv"
    with open(csv_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader(); w.writerows(rows)
    print(f"OK: {len(rows)} cells -> {csv_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
