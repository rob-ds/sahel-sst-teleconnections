"""COMMON data model of the preprocessing (D-16) and convention constants.

Every source adapter (`adapters.py`) returns fields in this model; the uniform pipeline
(`pipeline.py`) operates on it. Conventions (D-16):

- 1° grid (lon −180..180, ascending lat), canonical variable names, physical units;
- `processed` = NEUTRAL: ensemble mean, JAS by lead, **drift-corrected** anomalies
  `(start, lead, point)`, masked. **Detrend** and **precip standardization** belong to the
  ANALYSIS LAYER, they are NOT baked in here.
"""
from __future__ import annotations

import numpy as np
import xarray as xr

# --- Canonical (short) variable names used across the pipeline/processed ----------------
CANON = {
    "sst": {"long": "sea_surface_temperature",      "units": "degC"},
    "tp":  {"long": "total_precipitation",          "units": "mm day-1"},
    "msl": {"long": "mean_sea_level_pressure",      "units": "Pa"},
    "u":   {"long": "eastward_wind",                "units": "m s-1"},
    "v":   {"long": "northward_wind",               "units": "m s-1"},
    "q":   {"long": "specific_humidity",            "units": "kg kg-1"},
    "olr": {"long": "outgoing_longwave_radiation",  "units": "W m-2"},
}

# --- Map of LONG download names (config) → short canonical ones --------------------------
CANON_FROM_DOWNLOAD = {
    "mean_sea_level_pressure": "msl",
    "sea_surface_temperature": "sst",
    "total_precipitation": "tp",
    "u_component_of_wind": "u",
    "v_component_of_wind": "v",
    "specific_humidity": "q",
}

# --- DERIVED fields (D-16): computed on the GLOBAL grid with windspharm -----------------
DERIVED = {
    "chi":   "velocity_potential",
    "psi":   "atmosphere_horizontal_streamfunction",
    "uchi":  "divergent_eastward_wind",
    "vchi":  "divergent_northward_wind",
    "qu":    "eastward_moisture_flux",          # q*u (non-linear: compute, then anomaly/detrend)
    "qv":    "northward_moisture_flux",
    "qfdiv": "moisture_flux_divergence",
}

# --- Canonical dimensions --------------------------------------------------------------
DIM_TIME, DIM_LEAD, DIM_LAT, DIM_LON, DIM_MEMBER = "year", "lead", "lat", "lon", "member"

# --- Common period / climatology (D-16) ------------------------------------------------
BASELINE = (1993, 2016)        # years for climatology and study
SEASON_MONTHS = (7, 8, 9)      # JAS
ANALYSIS_LEADS = (1, 2, 3)     # D-13 (complete JAS with C3S leadtime 1-6)


def target_grid_1deg() -> xr.Dataset:
    """1° target grid (cell centres): lon −179.5..179.5, ascending lat −89.5..89.5.

    Format consumed by `xesmf.Regridder` (variables `lat`, `lon`).
    """
    lon = np.arange(-179.5, 180.0, 1.0)
    lat = np.arange(-89.5, 90.0, 1.0)
    return xr.Dataset(coords={"lat": ("lat", lat), "lon": ("lon", lon)})


def wrap_lon_180(ds: xr.Dataset, lon: str = DIM_LON) -> xr.Dataset:
    """Converts longitudes 0..360 → −180..180 and sorts ascending. Idempotent."""
    ds = ds.assign_coords({lon: (((ds[lon] + 180) % 360) - 180)})
    return ds.sortby(lon)


def ensure_lat_ascending(ds: xr.Dataset, lat: str = DIM_LAT) -> xr.Dataset:
    if float(ds[lat][0]) > float(ds[lat][-1]):
        ds = ds.sortby(lat)
    return ds
