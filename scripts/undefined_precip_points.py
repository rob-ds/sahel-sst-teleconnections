#!/usr/bin/env python
"""Which GPCC points does the MCA standardisation leave undefined, and why?

`mca_teleconnection._prep_field` divides each point by its interannual standard deviation, and a
point with zero variance becomes NaN. This script runs that exact step on the processed field,
over the Sahel box (the MCA domain) and over the West Africa box (the footprint domain), for the
primary and the detrended branch. It then opens the raw GPCC v2022 monthly files through the
manuscript's adapter and checks, at every undefined point, whether JAS rainfall really is zero or
constant in each of the 24 years, and how many gauges GPCC reports there.

Outputs (data/interim/metrics/):
  undefined_precip_summary.csv   counts and extent per domain and branch
  undefined_precip_points.csv    one row per undefined point, with its raw JAS statistics

Usage:
    python scripts/undefined_precip_points.py
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import xarray as xr

from sahelsst import config as C
from sahelsst.analysis import mca_teleconnection as MT
from sahelsst.analysis import screening as SC
from sahelsst.preprocess import adapters as A
from sahelsst.preprocess import model as MD
from sahelsst.preprocess import pipeline as P

NEAR_ZERO_STD = 1e-6                        # mm/day; flags float noise posing as variability


def _undefined(tp, box, detrend):
    """Grid points that are finite in `tp` but NaN after `_prep_field` (and the raw std)."""
    sub = SC.crop_basin(tp, {"box": box, "excludes": None})
    finite = np.isfinite(sub).all("year")
    z = MT._prep_field(tp, {"box": box, "excludes": None}, detrend=detrend,
                       standardize=True).unstack("space")
    undefined = finite & ~np.isfinite(z).all("year").reindex_like(finite)
    work = P.linear_detrend(sub) if detrend else sub
    return sub, finite, undefined, work.std("year")


def _extent(mask):
    pts = mask.where(mask, drop=True)
    if pts.size == 0:
        return dict(lon_min="", lon_max="", lat_min="", lat_max="")
    stacked = mask.stack(p=("lat", "lon"))
    on = stacked[stacked.values]
    lon, lat = on["lon"].values, on["lat"].values
    return dict(lon_min=float(lon.min()), lon_max=float(lon.max()),
                lat_min=float(lat.min()), lat_max=float(lat.max()))


def _gauges(paths):
    """Largest monthly gauge count of each point over JAS 1993-2016."""
    ds = xr.concat([xr.open_dataset(p)[["numgauge"]] for p in paths], dim="time")
    ng = MD.wrap_lon_180(ds)["numgauge"]
    ng = MD.ensure_lat_ascending(ng.to_dataset())["numgauge"]
    ng = ng.sel(time=ng["time"].dt.month.isin([7, 8, 9]))
    return ng.sel(time=slice("1993", "2016")).max("time").load()


def build_tables(cfg) -> tuple[list[dict], list[dict]]:
    """(summary rows, undefined-point rows); needs the raw GPCC files, writes nothing."""
    tp = MT.load_obs_precip(cfg)
    sahel = cfg["regions"]["SAHEL"]["box"]
    wafr = cfg["regression_domains"]["precip"]["box"]

    raw_dir = C.data_dir("raw", cfg) / "gpcc"
    paths = sorted(raw_dir.glob("full_data_monthly_v2022_*_10.nc"))
    paths = [p for p in paths if 1991 <= int(p.name.split("_")[4]) <= 2011]    # decades of 1993-2016
    raw = A.adapt_gpcc(paths)
    jas = P.extract_jas_obs(raw).sel(year=slice(1993, 2016)).load()
    wa_raw = SC.crop_basin(jas, {"box": wafr, "excludes": None})
    gauges = _gauges(paths)

    summary, points = [], []
    for branch, detrend in (("primary", False), ("detrend", True)):
        for name, box in (("sahel", sahel), ("west_africa", wafr)):
            sub, finite, undef, std = _undefined(tp, box, detrend)
            jr = wa_raw.reindex_like(sub)
            jmin, jmax = jr.min("year"), jr.max("year")
            is_zero = (jmax == 0) & (jmin == 0)
            is_const = (jmax == jmin)
            tiny = finite & (std > 0) & (std < NEAR_ZERO_STD) & ~undef
            n_und = int(undef.sum())
            summary.append(dict(
                branch=branch, domain=name, n_grid=int(sub.isel(year=0).size),
                n_defined_land=int(finite.sum()) - n_und, n_undefined=n_und,
                n_undefined_zero_every_year=int((undef & is_zero).sum()),
                n_undefined_constant_nonzero=int((undef & is_const & ~is_zero).sum()),
                n_undefined_not_constant=int((undef & ~is_const).sum()),
                n_constant_raw_but_defined=int((finite & is_const & ~undef).sum()),
                n_near_zero_std_defined=int(tiny.sum()),
                n_undefined_with_gauge=int((undef & (gauges.reindex_like(sub) > 0)).sum()),
                n_undefined_in_sahel_box=int(undef.sel(lat=slice(sahel[2], sahel[3]),
                                                       lon=slice(sahel[0], sahel[1])).sum()),
                **_extent(undef)))
            if branch == "primary" and name == "west_africa":
                st = undef.stack(p=("lat", "lon"))
                for lat, lon in st[st.values]["p"].values:
                    series = jr.sel(lat=lat, lon=lon)
                    points.append(dict(lon=float(lon), lat=float(lat),
                                       raw_jas_min_mm_day=float(series.min()),
                                       raw_jas_max_mm_day=float(series.max()),
                                       n_years_nonzero=int((series > 0).sum()),
                                       max_gauges_jas=int(gauges.sel(lat=lat, lon=lon))))
    return summary, points


def main() -> int:
    argparse.ArgumentParser(description=__doc__,
                            formatter_class=argparse.RawDescriptionHelpFormatter).parse_args()
    cfg = C.load_config()
    summary, points = build_tables(cfg)
    mdir = C.data_dir("interim", cfg) / "metrics"
    for name, rows in (("undefined_precip_summary.csv", summary),
                       ("undefined_precip_points.csv", points)):
        with open(mdir / name, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            for r in rows:
                w.writerow({k: repr(v) if isinstance(v, float) else v for k, v in r.items()})
        print(f"OK -> {mdir / name}  ({len(rows)} rows)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
