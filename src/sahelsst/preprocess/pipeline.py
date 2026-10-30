"""Uniform preprocessing stages (D-16), applied identically to every adapted source.

Order (per field): ensemble mean → JAS extraction by lead → (derive χ/ψ/flux) →
drift-corrected anomaly → 1° regrid. The resulting `processed` files are NEUTRAL.
`linear_detrend` and `standardize_precip` belong to the ANALYSIS LAYER (not to `processed`),
but live here as utilities for reuse.

Deterministic stages implemented; regrid (xesmf) and derived fields (windspharm) use lazy import
and require the `sahelsst` env.
"""
from __future__ import annotations

import numpy as np
import xarray as xr

from . import model as M

# lead → start month (D-13): lead 1=Jun, 2=May, 3=Apr (complete JAS with C3S fM 1-6)
LEAD_TO_START = {1: 6, 2: 5, 3: 4}


# --------------------------------------------------------------------------- #
# Ensemble
# --------------------------------------------------------------------------- #
def ensemble_mean(da: xr.DataArray) -> tuple[xr.DataArray, xr.DataArray]:
    """Returns (mean, spread=std) over the member dim if present; otherwise (da, None)."""
    if M.DIM_MEMBER not in da.dims:
        return da, None
    return da.mean(M.DIM_MEMBER, keep_attrs=True), da.std(M.DIM_MEMBER, keep_attrs=True)


# --------------------------------------------------------------------------- #
# Seasonal / lead extraction
# --------------------------------------------------------------------------- #
def extract_jas_by_lead(da: xr.DataArray, leads=M.ANALYSIS_LEADS) -> xr.DataArray:
    """Forecast (forecast_reference_time, forecastMonth, lat, lon) → (year, lead, lat, lon) JAS.

    For each lead, takes its start month (LEAD_TO_START), the forecastMonth whose valid month
    (`start + fM − 1`) ∈ {7,8,9}, and averages JAS. Requires coords `start_month`, `year`.
    """
    frt = "forecast_reference_time"
    present = set(np.unique(da["start_month"].values).tolist())
    out = []
    for lead in leads:
        sm = LEAD_TO_START[lead]
        if sm not in present:          # start month absent (e.g. UKMO 605 March only) → skip lead
            continue
        sub = da.where(da["start_month"] == sm, drop=True)
        fmonths = [m - sm + 1 for m in M.SEASON_MONTHS]      # fM falling in JAS
        sub = sub.sel(forecastMonth=fmonths).mean("forecastMonth", keep_attrs=True)
        sub = sub.swap_dims({frt: "year"}).reset_coords(drop=True)
        out.append(sub.assign_coords(lead=lead))
    return xr.concat(out, dim="lead")


def extract_jas_obs(da: xr.DataArray) -> xr.DataArray:
    """Monthly obs/reanalysis (time, lat, lon) → (year, lat, lon) JAS mean per year."""
    jas = da.sel(time=da["time"].dt.month.isin(M.SEASON_MONTHS))
    return jas.groupby("time.year").mean("time", keep_attrs=True)


# --------------------------------------------------------------------------- #
# Per-member indices (M4): per-member ONLY for the key indices (D-16)
# --------------------------------------------------------------------------- #
def region_mean(da: xr.DataArray, box, excludes=None) -> xr.DataArray:
    """Area mean (cos-lat) in a box [lon0,lon1,lat0,lat1], excluding sub-boxes."""
    lon0, lon1, lat0, lat1 = box
    sub = da.sel(lat=slice(lat0, lat1), lon=slice(lon0, lon1))
    for ex in (excludes or []):
        b = ex["box"]
        m = ((sub.lon >= b[0]) & (sub.lon <= b[1]) & (sub.lat >= b[2]) & (sub.lat <= b[3]))
        sub = sub.where(~m)
    w = np.cos(np.deg2rad(sub.lat))
    return sub.weighted(w).mean(("lat", "lon"))


def member_indices(jas_members: xr.DataArray, regions: dict, baseline=M.BASELINE) -> xr.DataArray:
    """Index per member and region (drift-corrected anomaly) → (member, lead, year, region).

    `regions` = {name: {"box":[...], "excludes":[...]}}. The climatology (drift) uses the
    ENSEMBLE mean per (lead, region) over the baseline, subtracted from each member.
    """
    series = []
    for name, spec in regions.items():
        idx = region_mean(jas_members, spec["box"], spec.get("excludes"))
        clim = idx.mean(M.DIM_MEMBER).sel(year=slice(*baseline)).mean("year")
        series.append((idx - clim).assign_coords(region=name))
    return xr.concat(series, dim="region")


# --------------------------------------------------------------------------- #
# Drift-corrected anomalies (D-16)
# --------------------------------------------------------------------------- #
def anomaly_drift(da: xr.DataArray, baseline=M.BASELINE) -> xr.DataArray:
    """Anomaly vs OWN climatology per (lead, point) [forecast] or per point [obs].

    For forecasts the `lead` dim already separates each start → the climatological mean per
    (lead, point) over the baseline removes the lead-dependent drift.
    """
    y = da["year"]
    clim = da.sel(year=slice(baseline[0], baseline[1])).mean("year", keep_attrs=True)
    return (da - clim)


# --------------------------------------------------------------------------- #
# Derived fields (windspharm) — GLOBAL grid; lazy import (env sahelsst)
# --------------------------------------------------------------------------- #
def derive_circulation(u: xr.DataArray, v: xr.DataArray) -> dict[str, xr.DataArray]:
    """χ (velocity potential), ψ (streamfunction) and divergent wind from GLOBAL (u, v).

    LINEAR operations → they commute with the detrend (D-16). Requires `windspharm`.
    """
    from windspharm.xarray import VectorWind  # lazy
    w = VectorWind(u, v)
    chi = w.velocitypotential()
    psi = w.streamfunction()
    uchi, vchi = w.irrotationalcomponent()
    return {"chi": chi, "psi": psi, "uchi": uchi, "vchi": vchi}


def moisture_flux(q: xr.DataArray, u: xr.DataArray, v: xr.DataArray) -> dict[str, xr.DataArray]:
    """Moisture flux q·u, q·v (NOT linear → compute here, then anomaly/detrend)."""
    return {"qu": (q * u).rename("qu"), "qv": (q * v).rename("qv")}


# --------------------------------------------------------------------------- #
# Regrid to 1° (xesmf) — lazy import (env sahelsst)
# --------------------------------------------------------------------------- #
def _add_bounds(ds: xr.Dataset) -> xr.Dataset:
    """Adds cell edges lat_b/lon_b (n+1) to a rectilinear grid, for conservative."""
    def edges(c):
        c = np.asarray(c, dtype=float)
        mid = (c[:-1] + c[1:]) / 2.0
        return np.concatenate([[c[0] - (c[1] - c[0]) / 2.0], mid,
                               [c[-1] + (c[-1] - c[-2]) / 2.0]])
    lat_b = np.clip(edges(ds[M.DIM_LAT].values), -90.0, 90.0)   # cells do not go past the pole
    return ds.assign_coords(lat_b=("lat_b", lat_b),
                            lon_b=("lon_b", edges(ds[M.DIM_LON].values)))


def regrid_to_1deg(da: xr.DataArray, method: str = "bilinear") -> xr.DataArray:
    """Regrid to the common 1° grid (D-16). `method`: 'bilinear' (smooth) | 'conservative' (precip).

    MASKED regrid recommended for SST/precip (avoid contaminating coasts) — TODO: pass mask.
    """
    target = M.target_grid_1deg()
    # Shortcut: if already ON the common grid (e.g. GPCC 1°), avoid xesmf (would be identity).
    if (da.sizes.get(M.DIM_LAT) == target[M.DIM_LAT].size
            and da.sizes.get(M.DIM_LON) == target[M.DIM_LON].size
            and np.allclose(da[M.DIM_LAT].values, target[M.DIM_LAT].values)
            and np.allclose(da[M.DIM_LON].values, target[M.DIM_LON].values)):
        return da
    import xesmf as xe  # lazy
    if method == "conservative":
        # conservative requires bounds (lat_b/lon_b = cell edges) on source and target
        src = _add_bounds(da.to_dataset(name=da.name))
        tgt = _add_bounds(target)
        regridder = xe.Regridder(src, tgt, "conservative", periodic=True)
        return regridder(da, keep_attrs=True)
    regridder = xe.Regridder(da.to_dataset(name=da.name), target, method, periodic=True)
    # skipna: do not contaminate near-complete points with coast/land NaN (SST)
    return regridder(da, keep_attrs=True, skipna=True, na_thres=0.5)


# --------------------------------------------------------------------------- #
# ANALYSIS LAYER (not baked into processed): detrend + standardization
# --------------------------------------------------------------------------- #
def linear_detrend(da: xr.DataArray, dim: str = "year") -> xr.DataArray:
    """Removes the linear trend per point along `dim` (D-16). Analysis switch."""
    coef = da.polyfit(dim=dim, deg=1)
    trend = xr.polyval(da[dim], coef.polyfit_coefficients)
    return da - trend


def standardize_precip(da: xr.DataArray, dim: str = "year"
                       ) -> tuple[xr.DataArray, xr.DataArray]:
    """z-score per point along `dim` (precip only, D-16). Returns (z, std)."""
    std = da.std(dim, keep_attrs=False)
    return da / std, std
