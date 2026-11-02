#!/usr/bin/env python3
"""Climatological mean state (ū, v̄, q̄ at 850) — for the moisture budget decomposition.

The decomposition (uq)′ = V̄·δq + q̄·δV + δV·δq (Held&Soden06/Seager10) needs the mean state
V̄=(ū,v̄) and q̄ (baseline climatology of the FULL field), which preprocessing did NOT persist
(anomalies only). Computed here: full JAS field → (ensemble mean in forecasts) → baseline
climatological mean → 1° regrid. Combined ECCC = mean of components.

Persists:  processed/era5/era5_{ubar,vbar,qbar}_850.nc  and
.../{tag}_{ubar,vbar,qbar}_850_lead{L}.nc
(internal variable ubar/vbar/qbar). Only systems with q850 (ncep out of the moisture budget).

Usage:  conda run -n sahelsst python scripts/03d_mean_state.py
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from sahelsst.config import data_dir, load_config, local_path
from sahelsst.preprocess import model as M
from sahelsst.preprocess import adapters as A
from sahelsst.preprocess import pipeline as P

LEVEL = 850
VARS = [("u", "ubar"), ("v", "vbar"), ("q", "qbar")]
ECCC = {"eccc_cansipsv3": ["eccc_s4", "eccc_s5"], "eccc_cansipsv2": ["eccc_s2", "eccc_s3"]}


def _save(da, name, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    da.rename(name).assign_coords(level=LEVEL).to_dataset(name=name).to_netcdf(path)


def _obs(cfg, skip):
    raw = data_dir("raw", cfg) / "era5" / "pressure_level"
    out = data_dir("processed", cfg) / "era5"; y0, y1 = M.BASELINE
    for var, bar in VARS:
        p = out / f"era5_{bar}_{LEVEL}.nc"
        if skip and p.exists():
            continue
        jas = P.extract_jas_obs(A.adapt_era5(raw / f"era5_{var}_{LEVEL}.nc", var))
        clim = jas.sel(year=slice(y0, y1)).mean("year", keep_attrs=True)
        _save(P.regrid_to_1deg(clim, method="bilinear"), bar, p)
    print("  era5 ✓")


def _fc_full_clim(tag_or_comps, kind, var, cfg):
    """Baseline climatological mean of the FULL field (ensemble mean); ECCC = mean of components."""
    raw = data_dir("raw", cfg); y0, y1 = M.BASELINE
    comps = ECCC.get(tag_or_comps, [tag_or_comps])
    clims = []
    for c in comps:
        if kind == "norcpm1":
            da = A.adapt_norcpm1(local_path("norcpm1_raw"), var, LEVEL)
        else:
            da = A.adapt_c3s(raw / "c3s" / f"{c}_{var}_{LEVEL}.nc", var)
        jas = P.extract_jas_by_lead(da).sel(year=slice(y0, y1)).mean(M.DIM_MEMBER, keep_attrs=True)
        clims.append(jas.mean("year", keep_attrs=True))          # climatological mean per lead
    return sum(clims) / len(clims)


def _forecast(tag, kind, cfg, leads, skip):
    out = data_dir("processed", cfg) / ("norcpm1" if kind == "norcpm1" else "c3s")
    outs = [out / f"{tag}_{bar}_{LEVEL}_lead{L}.nc" for _, bar in VARS for L in leads]
    if skip and all(p.exists() for p in outs):
        print(f"  {tag} already exists → skip"); return
    for var, bar in VARS:
        clim = P.regrid_to_1deg(_fc_full_clim(tag, kind, var, cfg), method="bilinear")
        for L in leads:
            _save(clim.sel(lead=L), bar, out / f"{tag}_{bar}_{LEVEL}_lead{L}.nc")
    print(f"  {tag} ✓")


def main() -> int:
    argparse.ArgumentParser(description=__doc__,
                            formatter_class=argparse.RawDescriptionHelpFormatter).parse_args()
    cfg = load_config()
    leads = tuple(cfg["forecast"].get("analysis_leads", list(M.ANALYSIS_LEADS)))
    skip = True
    print("mean state (ū, v̄, q̄ @850):")
    _obs(cfg, skip)
    excl = set(cfg["forecast"].get("analysis_exclude", []))
    fc = []
    for e in cfg["forecast"]["pool"]:
        tag = f"{e['centre']}_s{e['system']}"
        miss = {M.CANON_FROM_DOWNLOAD.get(m, m) for m in e.get("missing", [])}
        if tag in excl or "q" in miss:                 # excluded (ECCC comps, ukmo605) + ncep
            continue
        fc.append((tag, "c3s"))
    fc += [("eccc_cansipsv3", "c3s"), ("eccc_cansipsv2", "c3s"), ("norcpm1", "norcpm1")]
    for tag, kind in fc:
        try:
            _forecast(tag, kind, cfg, leads, skip)
        except Exception as exc:  # noqa: BLE001
            print(f"  ✗ {tag}: {exc}")
    print("OK — mean state ready.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
