"""Source adapters → common model (D-16).

Each `adapt_*` opens a RAW source and returns an `xr.DataArray` in the common model:
- canonical variable name (`model.CANON`), standard physical units;
- coords renamed to `lat`/`lon` (lon −180..180, ascending lat);
- forecasts keep `member` and the start/lead structure NOT yet cropped
  (JAS extraction by lead is a `pipeline` stage, not an adapter one).

The DETERMINISTIC parts (renaming, lon wrap, lat order) are implemented.
Those requiring verification against real data (NorCPM calendar, magnitude of the unit
conversions) or the env (nothing here) are marked with `TODO`.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import xarray as xr

from . import model as M

# --------------------------------------------------------------------------- #
# Unit conversions (D-16). Validate magnitudes against real data.
# --------------------------------------------------------------------------- #
def _k_to_degc(da: xr.DataArray) -> xr.DataArray:
    out = da - 273.15
    out.attrs["units"] = "degC"
    return out


def _tprate_to_mm_day(da: xr.DataArray) -> xr.DataArray:
    """C3S `tprate` [m s-1] (mean precip rate) → mm/day.

    mm/day = tprate [m/s] * 1000 [mm/m] * 86400 [s/day]. `tprate` is already a monthly mean RATE,
    so it does not depend on month length (unlike an accumulation). Validate magnitude vs
    GPCC (Sahel JAS ~ several mm/day).
    """
    out = da * 1000.0 * 86400.0
    out.attrs["units"] = "mm day-1"
    return out


# --------------------------------------------------------------------------- #
# C3S (seasonal-monthly): dims (number, forecast_reference_time, forecastMonth, lat, lon)
# --------------------------------------------------------------------------- #
_C3S_RENAME = {"latitude": M.DIM_LAT, "longitude": M.DIM_LON, "number": M.DIM_MEMBER}
# internal variable name -> canonical (resolved by inspection; varies by dataset)
_C3S_VARNAME = {"sst": "sst", "msl": "msl", "tprate": "tp", "u": "u", "v": "v", "q": "q"}


def adapt_c3s(path: str | Path, canon_var: str) -> xr.DataArray:
    """Opens a C3S file and puts it in the common model (lead/JAS not cropped).

    Returns a DataArray with dims (member, forecast_reference_time, forecastMonth, lat, lon),
    coord `start_month` derived from forecast_reference_time, canonical var and physical units.
    """
    ds = xr.open_dataset(path)
    ren = {k: v for k, v in _C3S_RENAME.items() if k in ds.dims or k in ds.coords}
    # the start-time dim is named differently by centre (forecast_reference_time
    # vs indexing_time) → detect it and normalize to 'forecast_reference_time'
    start_dim = next(d for d in ds.dims
                     if d not in ("latitude", "longitude", "number", "forecastMonth"))
    if start_dim != "forecast_reference_time":
        ren[start_dim] = "forecast_reference_time"
    ds = ds.rename(ren)
    # locate the only data variable and rename to canonical
    raw = list(ds.data_vars)[0]
    da = ds[raw].rename(canon_var)
    da = M.wrap_lon_180(da.to_dataset())[canon_var]
    da = M.ensure_lat_ascending(da.to_dataset())[canon_var]
    # start_month from forecast_reference_time (1993-03-01 → 3)
    frt = "forecast_reference_time"
    da = da.assign_coords(start_month=(frt, da[frt].dt.month.values),
                          year=(frt, da[frt].dt.year.values))
    # units
    if canon_var == "sst":
        da = _k_to_degc(da)
    elif canon_var == "tp":
        da = _tprate_to_mm_day(da)
    else:
        da.attrs["units"] = M.CANON.get(canon_var, {}).get("units", da.attrs.get("units", ""))
    return da


# --------------------------------------------------------------------------- #
# ERA5 (monthly means): dims (valid_time, lat, lon) at 0.25°
# --------------------------------------------------------------------------- #
def adapt_era5(path: str | Path, canon_var: str) -> xr.DataArray:
    """Monthly ERA5 → common model (monthly series `time`, lat/lon, 0.25°)."""
    ds = xr.open_dataset(path)
    ren = {}
    if "valid_time" in ds.coords or "valid_time" in ds.dims:
        ren["valid_time"] = "time"
    if "latitude" in ds.coords:
        ren["latitude"] = M.DIM_LAT
    if "longitude" in ds.coords:
        ren["longitude"] = M.DIM_LON
    ds = ds.rename(ren)
    # leftover coords/dims in ERA5 CDS: number (reanalysis, size 1), expver, pressure_level (size 1)
    for c in ("number", "expver"):
        if c in ds.coords:
            ds = ds.drop_vars(c)
    if "pressure_level" in ds.dims:
        ds = ds.squeeze("pressure_level", drop=True)
    raw = list(ds.data_vars)[0]
    da = ds[raw].rename(canon_var)
    da = M.wrap_lon_180(da.to_dataset())[canon_var]
    da = M.ensure_lat_ascending(da.to_dataset())[canon_var]
    if canon_var == "sst":
        da = _k_to_degc(da)
    # TODO(units): ERA5 tp [m] → mm; msl already in Pa; u/v/q already SI.
    return da


# --------------------------------------------------------------------------- #
# Observations
# --------------------------------------------------------------------------- #
def adapt_oisst(path: str | Path) -> xr.DataArray:
    """OISST v2.1 (sst.mon.mean.nc): monthly SST 0.25° → common model (degC)."""
    ds = xr.open_dataset(path)
    ren = {}
    if "latitude" in ds.coords:
        ren["latitude"] = M.DIM_LAT
    if "longitude" in ds.coords:
        ren["longitude"] = M.DIM_LON
    ds = ds.rename(ren)
    da = ds["sst"].rename("sst")
    da = M.wrap_lon_180(da.to_dataset())["sst"]
    da = M.ensure_lat_ascending(da.to_dataset())["sst"]
    # OISST already comes in degC (verify attribute). TODO: confirm units.
    return da


def adapt_gpcc(paths: list[str | Path]) -> xr.DataArray:
    """GPCC Full Data Monthly (.nc decades): monthly precip 1° → common model (mm/month).

    Concatenates the decades along time. GPCC `precip` is already in mm/month.
    """
    dss = [xr.open_dataset(p) for p in sorted(map(str, paths))]
    ds = xr.concat(dss, dim="time")
    ren = {}
    if "lat" not in ds.coords and "latitude" in ds.coords:
        ren["latitude"] = M.DIM_LAT
    if "lon" not in ds.coords and "longitude" in ds.coords:
        ren["longitude"] = M.DIM_LON
    ds = ds.rename(ren)
    da = ds["precip"].rename("tp")
    da = M.wrap_lon_180(da.to_dataset())["tp"]
    da = M.ensure_lat_ascending(da.to_dataset())["tp"]
    # GPCC `precip` is a monthly ACCUMULATION (mm/month) → mm/day dividing by each month's days
    da = da / da["time"].dt.days_in_month
    da.attrs["units"] = "mm day-1"
    return da


# --------------------------------------------------------------------------- #
# NorCPM1 (raw .nc4): dims (ensemble0=60, forecast_time1=7, lat=181, lon=360 0-360)
# --------------------------------------------------------------------------- #
# start months needed for leads 1-3 (Jun/May/Apr); Mar (lead 4) outside the cube (D-13)
_NORCPM_START_MONTHS = (4, 5, 6)


def _norcpm_prefix(canon_var: str, level: int | None) -> str:
    """NorCPM file prefix (tab_c3s) for (variable, level)."""
    if level is None:
        return {"sst": "sea_surface_temperature", "tp": "total_precipitation",
                "msl": "mean_sea_level_pressure"}[canon_var]
    if canon_var in ("u", "v"):
        return f"{canon_var}{level}_component_of_wind"
    if canon_var == "q":
        return f"specific_humidity_{level}"
    raise ValueError(f"NorCPM: unsupported variable/level: {canon_var}@{level}")


def adapt_norcpm1(root: str | Path, canon_var: str, level: int | None = None,
                  years=range(1993, 2017)) -> xr.DataArray:
    """Raw NorCPM1 (.nc4 per start) → common C3S-style cube (member, frt, forecastMonth, lat, lon).

    Reassembles the Apr/May/Jun starts (leads 1-3) × years. Time convention verified
    (2026-06-16): `forecast_time1` = hours since init (day 15); step 0 = first COMPLETE month
    after init (excludes the init month) → `forecastMonth = step + 2`, compatible with
    `extract_jas_by_lead` (selects by valid month). lon 0-360→−180..180, ascending lat,
    SSTK→degC, tp [monthly m]→mm/day (÷ days of the valid month).
    """
    base = Path(root) / "monthly" / "netcdf"
    prefix = _norcpm_prefix(canon_var, level)
    das = []
    for y in years:
        for m in _NORCPM_START_MONTHS:
            f = base / f"norcpm-cf-system1_hindcast1_{y}{m:02d}15" / f"{prefix}_bccr_1_{y}_{m}.nc4"
            if not f.exists():
                continue
            ds = xr.open_dataset(f, decode_times=False,
                                 chunks={"ensemble0": 20, "forecast_time1": -1})
            dv = next(v for v in ds.data_vars if v != "ensemble0_info")
            da = ds[dv].rename({"ensemble0": M.DIM_MEMBER, "g0_lat_2": M.DIM_LAT,
                                "g0_lon_3": M.DIM_LON, "forecast_time1": "forecastMonth"})
            nstep = da.sizes["forecastMonth"]
            da = da.assign_coords(forecastMonth=("forecastMonth",
                                                 (np.arange(nstep) + 2).astype(int)))
            da = da.expand_dims(forecast_reference_time=[np.datetime64(f"{y}-{m:02d}-01")])
            da = da.assign_coords(start_month=("forecast_reference_time", [m]),
                                  year=("forecast_reference_time", [y]))
            das.append(da.rename(canon_var))
    if not das:
        raise FileNotFoundError(f"NorCPM: no files for {prefix} in {base}")
    out = xr.concat(das, dim="forecast_reference_time")
    out = M.wrap_lon_180(out.to_dataset())[canon_var]
    out = M.ensure_lat_ascending(out.to_dataset())[canon_var]

    if canon_var == "sst":
        out = _k_to_degc(out)
    elif canon_var == "tp":
        # NorCPM `total_precipitation` is a mean RATE in m/day
        # (verified: Sahel ~1.6e-3 m → 1.6 mm/day)
        out = (out * 1000.0).rename(canon_var)          # m/day → mm/day
        out.attrs["units"] = "mm day-1"
    else:
        out.attrs["units"] = M.CANON.get(canon_var, {}).get("units", out.attrs.get("units", ""))
    return out
