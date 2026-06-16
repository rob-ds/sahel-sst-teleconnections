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
# GRIB var -> canónica (según inspección 2026-06-16)
_NORCPM_VARNAME = {
    "SSTK_GDS0_SFC": "sst", "U200_GDS0_ISBL": "u", "V200_GDS0_ISBL": "v",
    # ... (msl, q850, tp, olr): completar tras inventario fino
}


def adapt_norcpm1(start_dir: str | Path, canon_var: str, level: int | None = None) -> xr.DataArray:
    """NorCPM1 crudo (un start) → modelo común. Alineación por MES VÁLIDO (D-13/D-16).

    CONVENCIÓN DE TIEMPO (verificado 2026-06-16):
    - El crudo `.nc4` usa `forecast_time1` con units='hours', "offset from initial time";
      el **init es la fecha de la carpeta** `..._YYYYMMDD` (día 15). El tiempo del netcdf_derived
      (0..6, "months since 1900") es un PLACEHOLDER → NO usar.
    - `valid_date = init_date + offset_horas`; tomar su (año, mes). NorCPM, inicializado a día 15,
      **empieza en el primer mes COMPLETO siguiente** (excluye el mes de init), a diferencia de C3S.
      → NO indexar por posición; **seleccionar por mes válido** (JAS = meses {7,8,9}); el lead se
      asigna por **mes de init** (Jun→1, May→2, Abr→3), coherente con C3S.

    Implementación (deterministas claras; pendiente solo cablear con el env para abrir/concatenar):
    - leer `forecast_time1` (decode_times=False), calcular valid_date e indexar por (year, month);
    - renombrar GRIB→canónico (`_NORCPM_VARNAME`), `ensemble0`→`member`, wrap lon 0-360→−180..180,
      lat ascendente; unidades: SSTK [K]→degC, u/v m/s, q kg/kg.

    TODO(verificación final antes de resultados): confirmar start/end-of-month con un test empírico
    (correlación de SST NorCPM por paso vs OISST por mes candidato) — discrimina por el ciclo estacional.
    """
    raise NotImplementedError("adapt_norcpm1: cablear apertura/concatenación con el env (convención de tiempo ya resuelta)")
