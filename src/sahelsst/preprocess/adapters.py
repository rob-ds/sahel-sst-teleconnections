"""Adaptadores de fuente → modelo común (D-16).

Cada `adapt_*` abre una fuente CRUDA y devuelve un `xr.DataArray` en el modelo común:
- nombre de variable canónico (`model.CANON`), unidades físicas estándar;
- coords renombradas a `lat`/`lon` (lon −180..180, lat ascendente);
- forecasts conservan `member` y la estructura de start/lead SIN recortar todavía
  (la extracción de JAS por lead es una etapa del `pipeline`, no del adaptador).

Las partes DETERMINISTAS (renombrado, wrap de lon, orden de lat) están implementadas.
Las que requieren verificación contra datos reales (calendario NorCPM, magnitud de las
conversiones de unidades) o el env (nada aquí) están marcadas con `TODO`.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import xarray as xr

from . import model as M

# --------------------------------------------------------------------------- #
# Conversiones de unidades (D-16). Validar magnitudes contra datos reales.
# --------------------------------------------------------------------------- #
def _k_to_degc(da: xr.DataArray) -> xr.DataArray:
    out = da - 273.15
    out.attrs["units"] = "degC"
    return out


def _tprate_to_mm_day(da: xr.DataArray) -> xr.DataArray:
    """C3S `tprate` [m s-1] (tasa media de precip) → mm/día.

    mm/día = tprate [m/s] * 1000 [mm/m] * 86400 [s/día]. `tprate` ya es una TASA media del mes,
    así que no depende de la duración del mes (a diferencia de un acumulado). Validar magnitud vs
    GPCC (Sahel JAS ~ varios mm/día).
    """
    out = da * 1000.0 * 86400.0
    out.attrs["units"] = "mm day-1"
    return out


# --------------------------------------------------------------------------- #
# C3S (seasonal-monthly): dims (number, forecast_reference_time, forecastMonth, lat, lon)
# --------------------------------------------------------------------------- #
_C3S_RENAME = {"latitude": M.DIM_LAT, "longitude": M.DIM_LON, "number": M.DIM_MEMBER}
# nombre interno de la variable -> canónico (se resuelve por inspección; varía por dataset)
_C3S_VARNAME = {"sst": "sst", "msl": "msl", "tprate": "tp", "u": "u", "v": "v", "q": "q"}


def adapt_c3s(path: str | Path, canon_var: str) -> xr.DataArray:
    """Abre un fichero C3S y lo deja en el modelo común (sin recortar lead/JAS).

    Devuelve DataArray con dims (member, forecast_reference_time, forecastMonth, lat, lon),
    coord `start_month` derivada de forecast_reference_time, var canónica y unidades físicas.
    """
    ds = xr.open_dataset(path)
    ren = {k: v for k, v in _C3S_RENAME.items() if k in ds.dims or k in ds.coords}
    # la dim de tiempo de inicio se llama distinto según el centro (forecast_reference_time
    # vs indexing_time) → detectarla y normalizarla a 'forecast_reference_time'
    start_dim = next(d for d in ds.dims
                     if d not in ("latitude", "longitude", "number", "forecastMonth"))
    if start_dim != "forecast_reference_time":
        ren[start_dim] = "forecast_reference_time"
    ds = ds.rename(ren)
    # localizar la única variable de datos y renombrar a canónica
    raw = list(ds.data_vars)[0]
    da = ds[raw].rename(canon_var)
    da = M.wrap_lon_180(da.to_dataset())[canon_var]
    da = M.ensure_lat_ascending(da.to_dataset())[canon_var]
    # start_month desde forecast_reference_time (1993-03-01 → 3)
    frt = "forecast_reference_time"
    da = da.assign_coords(start_month=(frt, da[frt].dt.month.values),
                          year=(frt, da[frt].dt.year.values))
    # unidades
    if canon_var == "sst":
        da = _k_to_degc(da)
    elif canon_var == "tp":
        da = _tprate_to_mm_day(da)
    else:
        da.attrs["units"] = M.CANON.get(canon_var, {}).get("units", da.attrs.get("units", ""))
    return da


# --------------------------------------------------------------------------- #
# ERA5 (monthly means): dims (valid_time, lat, lon) a 0.25°
# --------------------------------------------------------------------------- #
def adapt_era5(path: str | Path, canon_var: str) -> xr.DataArray:
    """ERA5 mensual → modelo común (serie mensual `time`, lat/lon, 0.25°)."""
    ds = xr.open_dataset(path)
    ren = {}
    if "valid_time" in ds.coords or "valid_time" in ds.dims:
        ren["valid_time"] = "time"
    if "latitude" in ds.coords:
        ren["latitude"] = M.DIM_LAT
    if "longitude" in ds.coords:
        ren["longitude"] = M.DIM_LON
    ds = ds.rename(ren)
    # coords/dim sobrantes en ERA5 CDS: number (reanálisis, tam 1), expver, pressure_level (tam 1)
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
    # TODO(unidades): ERA5 tp [m] → mm; msl ya en Pa; u/v/q ya en SI.
    return da


# --------------------------------------------------------------------------- #
# Observaciones
# --------------------------------------------------------------------------- #
def adapt_oisst(path: str | Path) -> xr.DataArray:
    """OISST v2.1 (sst.mon.mean.nc): SST mensual 0.25° → modelo común (degC)."""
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
    # OISST ya viene en degC (verificar atributo). TODO: confirmar unidades.
    return da


def adapt_gpcc(paths: list[str | Path]) -> xr.DataArray:
    """GPCC Full Data Monthly (décadas .nc): precip mensual 1° → modelo común (mm/mes).

    Concatena las décadas a lo largo del tiempo. GPCC `precip` ya está en mm/mes.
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
    # GPCC `precip` es ACUMULADO mensual (mm/mes) → mm/día dividiendo por los días de cada mes
    da = da / da["time"].dt.days_in_month
    da.attrs["units"] = "mm day-1"
    return da


# --------------------------------------------------------------------------- #
# NorCPM1 (crudo .nc4): dims (ensemble0=60, forecast_time1=7, lat=181, lon=360 0-360)
# --------------------------------------------------------------------------- #
# meses de inicio necesarios para leads 1-3 (Jun/May/Abr); Mar (lead 4) fuera del cubo (D-13)
_NORCPM_START_MONTHS = (4, 5, 6)


def _norcpm_prefix(canon_var: str, level: int | None) -> str:
    """Prefijo de fichero NorCPM (tab_c3s) para (variable, nivel)."""
    if level is None:
        return {"sst": "sea_surface_temperature", "tp": "total_precipitation",
                "msl": "mean_sea_level_pressure"}[canon_var]
    if canon_var in ("u", "v"):
        return f"{canon_var}{level}_component_of_wind"
    if canon_var == "q":
        return f"specific_humidity_{level}"
    raise ValueError(f"NorCPM: variable/nivel no soportado: {canon_var}@{level}")


def adapt_norcpm1(root: str | Path, canon_var: str, level: int | None = None,
                  years=range(1993, 2017)) -> xr.DataArray:
    """NorCPM1 crudo (.nc4 por start) → cubo común estilo C3S (member, frt, forecastMonth, lat, lon).

    Reensambla los starts de Abr/May/Jun (leads 1-3) × años. Convención de tiempo verificada
    (2026-06-16): `forecast_time1` = horas desde init (día 15); el step 0 = primer mes COMPLETO
    tras el init (excluye el mes de init) → `forecastMonth = step + 2`, compatible con
    `extract_jas_by_lead` (selecciona por mes válido). lon 0-360→−180..180, lat ascendente,
    SSTK→degC, tp [m mensual]→mm/día (÷ días del mes válido).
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
        raise FileNotFoundError(f"NorCPM: sin ficheros para {prefix} en {base}")
    out = xr.concat(das, dim="forecast_reference_time")
    out = M.wrap_lon_180(out.to_dataset())[canon_var]
    out = M.ensure_lat_ascending(out.to_dataset())[canon_var]

    if canon_var == "sst":
        out = _k_to_degc(out)
    elif canon_var == "tp":
        # NorCPM `total_precipitation` es TASA media en m/día (verificado: Sahel ~1.6e-3 m → 1.6 mm/día)
        out = (out * 1000.0).rename(canon_var)          # m/día → mm/día
        out.attrs["units"] = "mm day-1"
    else:
        out.attrs["units"] = M.CANON.get(canon_var, {}).get("units", out.attrs.get("units", ""))
    return out
