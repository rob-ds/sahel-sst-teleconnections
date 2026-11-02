#!/usr/bin/env python3
"""Combine the 2 components of each ECCC CanSIPS version into one system (D-11, 2026-06-22).

CanSIPS is the COMBINATION of 2 models (CDS exposes them as separate systems). The operational
product = their blend. Built here:
  eccc_cansipsv3 = mean(eccc_s4 [CanESM5.1], eccc_s5 [GEM5.2-NEMO])
  eccc_cansipsv2 = mean(eccc_s2 [CanCM4i],   eccc_s3 [GEM-NEMO])

- LINEAR fields (processed anomalies: sst, tp, msl, u/v 200/850, q850): mean of components
  (the anomaly of the mean = mean of the anomalies).
- Moisture flux qu/qv (NONlinear): flux of the COMBINED FULL field = q̄_comb·ū_comb, recomputed
  from raw (mean of the ensemble means of the 2 components), then anomaly+regrid.
- idx per member (M4): the members of the 2 components are concatenated.

The components are EXCLUDED from the main cube (analysis_exclude) → kept for the supplementary.

Usage:  conda run -n sahelsst python scripts/03c_eccc_combine.py
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import xarray as xr

from sahelsst.config import data_dir, load_config
from sahelsst.preprocess import model as M
from sahelsst.preprocess import adapters as A
from sahelsst.preprocess import pipeline as P

GROUPS = {"eccc_cansipsv3": ["eccc_s4", "eccc_s5"], "eccc_cansipsv2": ["eccc_s2", "eccc_s3"]}
LINEAR = ["sst", "tp", "msl", "u_200", "v_200", "u_850", "v_850", "q_850"]
IDX_VARS = ["sst", "tp"]              # indices per member (M4)
LEVEL = 850


def _inner(var):                      # internal variable name in the nc (no level)
    return var.split("_")[0]


def _combine_linear(comb, comps, proc, leads):
    for var in LINEAR:
        iv = _inner(var)
        for L in leads:
            fs = [proc / "c3s" / f"{c}_{var}_lead{L}.nc" for c in comps]
            if not all(f.exists() for f in fs):
                continue
            ds = [xr.open_dataset(f) for f in fs]
            out = (sum(d[iv] for d in ds) / len(ds)).to_dataset(name=iv)
            sp = iv + "_spread"
            if sp in ds[0]:
                out[sp] = sum(d[sp] for d in ds) / len(ds)
            out.to_netcdf(proc / "c3s" / f"{comb}_{var}_lead{L}.nc")
            for d in ds:
                d.close()
    # idx per member: concatenate the members of the components
    for var in IDX_VARS:
        fs = [proc / "c3s" / f"{c}_{var}_idx_members.nc" for c in comps]
        if not all(f.exists() for f in fs):
            continue
        idx = xr.concat([xr.open_dataset(f)[f"{var}_index"] for f in fs], dim=M.DIM_MEMBER)
        idx.to_dataset(name=f"{var}_index").to_netcdf(proc / "c3s" / f"{comb}_{var}_idx_members.nc")


def _combine_flux(comb, comps, cfg, proc, leads):
    raw = data_dir("raw", cfg); y0, y1 = M.BASELINE

    def _full(var):                   # ensemble mean of the FULL field, combined across components
        das = []
        for c in comps:
            da = A.adapt_c3s(raw / "c3s" / f"{c}_{var}_{LEVEL}.nc", var)
            da = P.extract_jas_by_lead(da).sel(year=slice(y0, y1)).mean(M.DIM_MEMBER, keep_attrs=True)
            das.append(da)
        return sum(das) / len(das)

    flux = P.moisture_flux(_full("q"), _full("u"), _full("v"))     # q̄_comb·ū_comb (combined field)
    for name in ("qu", "qv"):
        a = P.regrid_to_1deg(P.anomaly_drift(flux[name]), method="bilinear")
        for L in leads:
            a.sel(lead=L).rename(name).assign_coords(level=LEVEL).to_dataset(name=name).to_netcdf(
                proc / "c3s" / f"{comb}_{name}_{LEVEL}_lead{L}.nc")


def main() -> int:
    argparse.ArgumentParser(description=__doc__,
                            formatter_class=argparse.RawDescriptionHelpFormatter).parse_args()
    cfg = load_config()
    proc = data_dir("processed", cfg)
    leads = tuple(cfg["forecast"].get("analysis_leads", list(M.ANALYSIS_LEADS)))
    for comb, comps in GROUPS.items():
        print(f"{comb} = mean({', '.join(comps)})")
        _combine_linear(comb, comps, proc, leads)
        print("  linear + idx ✓")
        _combine_flux(comb, comps, cfg, proc, leads)
        print("  qu/qv (combined flux) ✓")
    print("OK — ECCC combined. Remember to exclude the components in config.analysis_exclude.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
