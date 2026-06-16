"""Modelo de datos COMÚN del preprocesado (D-16) y constantes de convención.

Todo adaptador de fuente (`adapters.py`) devuelve campos en este modelo; el pipeline
uniforme (`pipeline.py`) opera sobre él. Convenciones (D-16):

- malla 1° (lon −180..180, lat ascendente), nombres canónicos de variable, unidades físicas;
- `processed` = NEUTRO: media de ensemble, JAS por lead, anomalías con **deriva corregida**
  `(start, lead, punto)`, enmascarado. El **detrend** y la **estandarización de precip** son de
  la CAPA DE ANÁLISIS, NO se hornean aquí.
"""
from __future__ import annotations

import numpy as np
import xarray as xr

# --- Nombres canónicos de variable (cortos) usados en todo el pipeline/processed --------
CANON = {
    "sst": {"long": "sea_surface_temperature",      "units": "degC"},
    "tp":  {"long": "total_precipitation",          "units": "mm month-1"},
    "msl": {"long": "mean_sea_level_pressure",      "units": "Pa"},
    "u":   {"long": "eastward_wind",                "units": "m s-1"},
    "v":   {"long": "northward_wind",               "units": "m s-1"},
    "q":   {"long": "specific_humidity",            "units": "kg kg-1"},
    "olr": {"long": "outgoing_longwave_radiation",  "units": "W m-2"},
}

# --- Mapa nombres LARGOS de descarga (config) → canónicos cortos ------------------------
CANON_FROM_DOWNLOAD = {
    "mean_sea_level_pressure": "msl",
    "sea_surface_temperature": "sst",
    "total_precipitation": "tp",
    "u_component_of_wind": "u",
    "v_component_of_wind": "v",
    "specific_humidity": "q",
}

# --- Campos DERIVADOS (D-16): se calculan en malla GLOBAL con windspharm ----------------
DERIVED = {
    "chi":   "velocity_potential",
    "psi":   "atmosphere_horizontal_streamfunction",
    "uchi":  "divergent_eastward_wind",
    "vchi":  "divergent_northward_wind",
    "qu":    "eastward_moisture_flux",          # q*u (no lineal: calcular y luego anomalía/detrend)
    "qv":    "northward_moisture_flux",
    "qfdiv": "moisture_flux_divergence",
}

# --- Dimensiones canónicas -------------------------------------------------------------
DIM_TIME, DIM_LEAD, DIM_LAT, DIM_LON, DIM_MEMBER = "year", "lead", "lat", "lon", "member"

# --- Periodo / climatología común (D-16) -----------------------------------------------
BASELINE = (1993, 2016)        # años para climatología y estudio
SEASON_MONTHS = (7, 8, 9)      # JAS
ANALYSIS_LEADS = (1, 2, 3)     # D-13 (JAS completo con leadtime C3S 1-6)


def target_grid_1deg() -> xr.Dataset:
    """Malla objetivo 1° (centros de celda): lon −179.5..179.5, lat −89.5..89.5 ascendente.

    Formato que consume `xesmf.Regridder` (variables `lat`, `lon`).
    """
    lon = np.arange(-179.5, 180.0, 1.0)
    lat = np.arange(-89.5, 90.0, 1.0)
    return xr.Dataset(coords={"lat": ("lat", lat), "lon": ("lon", lon)})


def wrap_lon_180(ds: xr.Dataset, lon: str = DIM_LON) -> xr.Dataset:
    """Pasa longitudes 0..360 → −180..180 y ordena ascendente. Idempotente."""
    ds = ds.assign_coords({lon: (((ds[lon] + 180) % 360) - 180)})
    return ds.sortby(lon)


def ensure_lat_ascending(ds: xr.Dataset, lat: str = DIM_LAT) -> xr.Dataset:
    if float(ds[lat][0]) > float(ds[lat][-1]):
        ds = ds.sortby(lat)
    return ds
