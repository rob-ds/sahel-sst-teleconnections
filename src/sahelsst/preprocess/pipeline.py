"""Etapas uniformes del preprocesado (D-16), aplicadas igual a toda fuente adaptada.

Orden (por campo): media de ensemble → extracción JAS por lead → (derivar χ/ψ/flujo) →
anomalía con deriva corregida → regrid 1°. Los `processed` resultantes son NEUTROS.
`linear_detrend` y `standardize_precip` pertenecen a la CAPA DE ANÁLISIS (no a `processed`),
pero viven aquí como utilidades para reutilizarlas.

Deterministas implementadas; regrid (xesmf) y derivados (windspharm) usan import perezoso
y requieren el env `sahelsst`.
"""
from __future__ import annotations

import numpy as np
import xarray as xr

from . import model as M

# lead → start month (D-13): lead 1=Jun, 2=May, 3=Abr (JAS completo con fM C3S 1-6)
LEAD_TO_START = {1: 6, 2: 5, 3: 4}


# --------------------------------------------------------------------------- #
# Ensemble
# --------------------------------------------------------------------------- #
def ensemble_mean(da: xr.DataArray) -> tuple[xr.DataArray, xr.DataArray]:
    """Devuelve (media, spread=std) sobre la dim de miembros si existe; si no, (da, None)."""
    if M.DIM_MEMBER not in da.dims:
        return da, None
    return da.mean(M.DIM_MEMBER, keep_attrs=True), da.std(M.DIM_MEMBER, keep_attrs=True)


# --------------------------------------------------------------------------- #
# Extracción estacional / lead
# --------------------------------------------------------------------------- #
def extract_jas_by_lead(da: xr.DataArray, leads=M.ANALYSIS_LEADS) -> xr.DataArray:
    """Forecast (forecast_reference_time, forecastMonth, lat, lon) → (year, lead, lat, lon) JAS.

    Para cada lead se toma su start month (LEAD_TO_START), los forecastMonth cuyo mes válido
    (`start + fM − 1`) ∈ {7,8,9}, y se promedia JAS. Requiere coords `start_month`, `year`.
    """
    frt = "forecast_reference_time"
    present = set(np.unique(da["start_month"].values).tolist())
    out = []
    for lead in leads:
        sm = LEAD_TO_START[lead]
        if sm not in present:          # start month ausente (p.ej. UKMO 605 solo marzo) → omitir lead
            continue
        sub = da.where(da["start_month"] == sm, drop=True)
        fmonths = [m - sm + 1 for m in M.SEASON_MONTHS]      # fM que caen en JAS
        sub = sub.sel(forecastMonth=fmonths).mean("forecastMonth", keep_attrs=True)
        sub = sub.swap_dims({frt: "year"}).reset_coords(drop=True)
        out.append(sub.assign_coords(lead=lead))
    return xr.concat(out, dim="lead")


def extract_jas_obs(da: xr.DataArray) -> xr.DataArray:
    """Obs/reanálisis mensual (time, lat, lon) → (year, lat, lon) media JAS por año."""
    jas = da.sel(time=da["time"].dt.month.isin(M.SEASON_MONTHS))
    return jas.groupby("time.year").mean("time", keep_attrs=True)


# --------------------------------------------------------------------------- #
# Índices por miembro (M4): per-miembro SOLO para los índices clave (D-16)
# --------------------------------------------------------------------------- #
def region_mean(da: xr.DataArray, box, excludes=None) -> xr.DataArray:
    """Media de área (cos-lat) en una caja [lon0,lon1,lat0,lat1], excluyendo sub-cajas."""
    lon0, lon1, lat0, lat1 = box
    sub = da.sel(lat=slice(lat0, lat1), lon=slice(lon0, lon1))
    for ex in (excludes or []):
        b = ex["box"]
        m = ((sub.lon >= b[0]) & (sub.lon <= b[1]) & (sub.lat >= b[2]) & (sub.lat <= b[3]))
        sub = sub.where(~m)
    w = np.cos(np.deg2rad(sub.lat))
    return sub.weighted(w).mean(("lat", "lon"))


def member_indices(jas_members: xr.DataArray, regions: dict, baseline=M.BASELINE) -> xr.DataArray:
    """Índice por miembro y región (anomalía con deriva corregida) → (member, lead, year, region).

    `regions` = {nombre: {"box":[...], "excludes":[...]}}. La climatología (deriva) usa la
    media de ENSEMBLE por (lead, región) sobre el baseline, restada a cada miembro.
    """
    series = []
    for name, spec in regions.items():
        idx = region_mean(jas_members, spec["box"], spec.get("excludes"))
        clim = idx.mean(M.DIM_MEMBER).sel(year=slice(*baseline)).mean("year")
        series.append((idx - clim).assign_coords(region=name))
    return xr.concat(series, dim="region")


# --------------------------------------------------------------------------- #
# Anomalías con deriva corregida (D-16)
# --------------------------------------------------------------------------- #
def anomaly_drift(da: xr.DataArray, baseline=M.BASELINE) -> xr.DataArray:
    """Anomalía vs climatología PROPIA por (lead, punto) [forecast] o por punto [obs].

    Para forecasts la dim `lead` ya separa cada start → la media climatológica por (lead, punto)
    sobre el baseline elimina la deriva dependiente del lead.
    """
    y = da["year"]
    clim = da.sel(year=slice(baseline[0], baseline[1])).mean("year", keep_attrs=True)
    return (da - clim)


# --------------------------------------------------------------------------- #
# Derivados (windspharm) — malla GLOBAL; import perezoso (env sahelsst)
# --------------------------------------------------------------------------- #
def derive_circulation(u: xr.DataArray, v: xr.DataArray) -> dict[str, xr.DataArray]:
    """χ (velocity potential), ψ (streamfunction) y viento divergente desde (u, v) GLOBALES.

    Operaciones LINEALES → conmutan con el detrend (D-16). Requiere `windspharm`.
    """
    from windspharm.xarray import VectorWind  # perezoso
    w = VectorWind(u, v)
    chi = w.velocitypotential()
    psi = w.streamfunction()
    uchi, vchi = w.irrotationalcomponent()
    return {"chi": chi, "psi": psi, "uchi": uchi, "vchi": vchi}


def moisture_flux(q: xr.DataArray, u: xr.DataArray, v: xr.DataArray) -> dict[str, xr.DataArray]:
    """Flujo de humedad q·u, q·v (NO lineal → calcular aquí y luego anomalía/detrend)."""
    return {"qu": (q * u).rename("qu"), "qv": (q * v).rename("qv")}


# --------------------------------------------------------------------------- #
# Regrid a 1° (xesmf) — import perezoso (env sahelsst)
# --------------------------------------------------------------------------- #
def _add_bounds(ds: xr.Dataset) -> xr.Dataset:
    """Añade aristas de celda lat_b/lon_b (n+1) a una malla rectilínea, para conservative."""
    def edges(c):
        c = np.asarray(c, dtype=float)
        mid = (c[:-1] + c[1:]) / 2.0
        return np.concatenate([[c[0] - (c[1] - c[0]) / 2.0], mid,
                               [c[-1] + (c[-1] - c[-2]) / 2.0]])
    lat_b = np.clip(edges(ds[M.DIM_LAT].values), -90.0, 90.0)   # las celdas no pasan del polo
    return ds.assign_coords(lat_b=("lat_b", lat_b),
                            lon_b=("lon_b", edges(ds[M.DIM_LON].values)))


def regrid_to_1deg(da: xr.DataArray, method: str = "bilinear") -> xr.DataArray:
    """Regrid a la malla común 1° (D-16). `method`: 'bilinear' (suaves) | 'conservative' (precip).

    Regrid ENMASCARADO recomendado para SST/precip (no contaminar costas) — TODO: pasar máscara.
    """
    target = M.target_grid_1deg()
    # Atajo: si ya está EN la malla común (p.ej. GPCC 1°), evitar xesmf (sería identidad).
    if (da.sizes.get(M.DIM_LAT) == target[M.DIM_LAT].size
            and da.sizes.get(M.DIM_LON) == target[M.DIM_LON].size
            and np.allclose(da[M.DIM_LAT].values, target[M.DIM_LAT].values)
            and np.allclose(da[M.DIM_LON].values, target[M.DIM_LON].values)):
        return da
    import xesmf as xe  # perezoso
    if method == "conservative":
        # conservative requiere bounds (lat_b/lon_b = aristas de celda) en origen y destino
        src = _add_bounds(da.to_dataset(name=da.name))
        tgt = _add_bounds(target)
        regridder = xe.Regridder(src, tgt, "conservative", periodic=True)
        return regridder(da, keep_attrs=True)
    regridder = xe.Regridder(da.to_dataset(name=da.name), target, method, periodic=True)
    # skipna: no contaminar con NaN de costa/tierra (SST) los puntos casi-completos
    return regridder(da, keep_attrs=True, skipna=True, na_thres=0.5)


# --------------------------------------------------------------------------- #
# CAPA DE ANÁLISIS (no se hornea en processed): detrend + estandarización
# --------------------------------------------------------------------------- #
def linear_detrend(da: xr.DataArray, dim: str = "year") -> xr.DataArray:
    """Quita la tendencia lineal por punto a lo largo de `dim` (D-16). Switch de análisis."""
    coef = da.polyfit(dim=dim, deg=1)
    trend = xr.polyval(da[dim], coef.polyfit_coefficients)
    return da - trend


def standardize_precip(da: xr.DataArray, dim: str = "year"
                       ) -> tuple[xr.DataArray, xr.DataArray]:
    """z-score por punto a lo largo de `dim` (solo precip, D-16). Devuelve (z, std)."""
    std = da.std(dim, keep_attrs=False)
    return da / std, std
