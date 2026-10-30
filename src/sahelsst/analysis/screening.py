"""Wiring of the SST screening (D-10) to the neutral `processed` files (D-16).

`sst_skill.py` contains the pure SCIENCE (ACC, Monte Carlo field significance, MSSS) on
`(time, space)` arrays. This module is the BRIDGE to the real data: it reads the files
`data/processed/.../{sistema}_sst_lead{N}.nc` (ensemble mean, drift-corrected JAS anomalies,
1° grid) and the observed SST (OISST), crops each BASIN, applies the optional detrend
(analysis switch; **primary = full signal**, detrend = attribution supplement — D-16 rev.
2026-06-17) and produces one record per **(system, basin, lead)**.

Decision D-13: the gate is **per basin** (not AND of the three) and the **broad set** of
combinations is kept for the fidelity↔ACC scatter. That is why it is NOT collapsed here with
`select_systems` (which does AND across regions): the science is called per combination and a
flat table is emitted.

Besides the gate (field significance of the point-by-point ACC), a **continuous scalar skill** is
reported per combination for the X axis of the scatter (D-13):
- `acc_index`  : ACC of the area index (cos-lat mean of the basin) — Niño3.4 analogue.
- `msss_index` : MSSS/Murphy of the same index (amplitude+bias, reinforces the ACC).
"""
from __future__ import annotations

from dataclasses import dataclass, asdict

import numpy as np
import xarray as xr

from .. import config as C
from ..preprocess import pipeline as P
from . import sst_skill as S

BASINS = ("PAC", "ATL", "MED")


# --------------------------------------------------------------------------- #
# IO: locate and open the processed SST of each source
# --------------------------------------------------------------------------- #
def list_systems(cfg: dict | None = None) -> list[str]:
    """Systems with processed SST (C3S + NorCPM1), excluding the vetoed ones (config)."""
    cfg = cfg or C.load_config()
    proc = C.data_dir("processed", cfg)
    excl = set(cfg.get("forecast", {}).get("analysis_exclude", []))
    systems = sorted(p.name[: -len("_sst_lead1.nc")]
                     for p in (proc / "c3s").glob("*_sst_lead1.nc"))
    if (proc / "norcpm1" / "norcpm1_sst_lead1.nc").exists():
        systems.append("norcpm1")
    return [s for s in systems if s not in excl]


def sst_path(system: str, lead: int, cfg: dict | None = None):
    """Path of the processed SST file of a (system, lead)."""
    cfg = cfg or C.load_config()
    proc = C.data_dir("processed", cfg)
    sub = "norcpm1" if system == "norcpm1" else "c3s"
    return proc / sub / f"{system}_sst_lead{lead}.nc"


def load_sst(system: str, lead: int, cfg: dict | None = None) -> xr.DataArray:
    """Ensemble-mean SST (year, lat, lon) of a (system, lead)."""
    return xr.open_dataset(sst_path(system, lead, cfg))["sst"]


def load_obs_sst(cfg: dict | None = None) -> xr.DataArray:
    """Processed observed SST (OISST) (year, lat, lon)."""
    cfg = cfg or C.load_config()
    proc = C.data_dir("processed", cfg)
    return xr.open_dataset(proc / "obs" / "oisst_sst.nc")["sst"]


# --------------------------------------------------------------------------- #
# Basin cropping and conversion to (time, space)
# --------------------------------------------------------------------------- #
def basin_spec(cfg: dict, basin: str) -> dict:
    """{'box': [...], 'excludes': [...]} of a basin from config.regions."""
    r = cfg["regions"][basin]
    return {"box": r["box"], "excludes": r.get("exclude")}


def crop_basin(da: xr.DataArray, spec: dict) -> xr.DataArray:
    """Crops the basin box and masks (NaN) the excluded sub-boxes (e.g. Black Sea)."""
    lon0, lon1, lat0, lat1 = spec["box"]
    sub = da.sel(lat=slice(lat0, lat1), lon=slice(lon0, lon1))
    for ex in (spec.get("excludes") or []):
        b = ex["box"]
        m = (sub.lon >= b[0]) & (sub.lon <= b[1]) & (sub.lat >= b[2]) & (sub.lat <= b[3])
        sub = sub.where(~m)
    return sub


def to_time_space(da: xr.DataArray, dim: str = "year") -> xr.DataArray:
    """(year, lat, lon) → (year, space) with MultiIndex (lat,lon) to rebuild maps."""
    return da.stack(space=("lat", "lon")).transpose(dim, "space")


# --------------------------------------------------------------------------- #
# Driver: one record per (system, basin, lead)
# --------------------------------------------------------------------------- #
@dataclass
class ScreenRecord:
    system: str
    basin: str
    lead: int
    detrend: bool
    n_points: int
    n_significant: int
    significant_fraction: float
    field_pvalue: float
    passes: bool
    acc_index: float
    msss_index: float

    def row(self) -> dict:
        return asdict(self)


def _align(h: xr.DataArray, o: xr.DataArray) -> tuple[xr.DataArray, xr.DataArray]:
    """Common years and grid (both 1° 1993-2016; cropped by the same box → same coords)."""
    yrs = np.intersect1d(h["year"].values, o["year"].values)
    return h.sel(year=yrs), o.sel(year=yrs)


def screen_combo(
    system: str,
    basin: str,
    lead: int,
    obs: xr.DataArray,
    cfg: dict,
    *,
    detrend: bool = False,  # primary = full signal (D-16 rev. 2026-06-17)
    n_surrogates: int = 1000,
    seed: int | None = 0,
) -> tuple[ScreenRecord, xr.DataArray]:
    """Screening of one combination. Returns the record and the FDR mask map (lat, lon)."""
    spec = basin_spec(cfg, basin)
    h = crop_basin(load_sst(system, lead, cfg), spec)
    o = crop_basin(obs, spec)
    h, o = _align(h, o)
    o = o.sel(lat=h["lat"], lon=h["lon"])             # identical coords after the same crop

    if detrend:                                        # analysis switch (D-16), each its own trend
        h = P.linear_detrend(h)
        o = P.linear_detrend(o)

    hs = to_time_space(h)
    os_ = to_time_space(o)
    fs = S.acc_field_significance(
        hs.values, os_.values,
        level=float(cfg.get("teleconnection_metrics", {}).get("field_level", 95.0)),
        n_surrogates=n_surrogates, seed=seed,
    )

    # Continuous scalar skill (X axis of the D-13 scatter): basin cos-lat area index.
    h_idx = P.region_mean(h, spec["box"], spec.get("excludes"))
    o_idx = P.region_mean(o, spec["box"], spec.get("excludes"))
    acc_idx = float(S.acc_map(h_idx.values, o_idx.values))
    msss_idx = float(S.msss(h_idx.values, o_idx.values).msss)

    rec = ScreenRecord(
        system=system, basin=basin, lead=lead, detrend=detrend,
        n_points=fs.n_points, n_significant=fs.n_significant,
        significant_fraction=fs.significant_fraction, field_pvalue=fs.field_pvalue,
        passes=bool(fs.passes), acc_index=acc_idx, msss_index=msss_idx,
    )
    # FDR map rebuilt to (lat, lon) for Fig S1
    mask = os_.isel(year=0).copy(data=fs.significant_mask_fdr).unstack("space")
    mask = mask.reset_coords(drop=True).rename(f"{system}_{basin}_lead{lead}")
    return rec, mask


def screen_all(
    cfg: dict | None = None,
    *,
    systems: list[str] | None = None,
    basins: tuple[str, ...] = BASINS,
    leads: tuple[int, ...] | None = None,
    detrend: bool = False,  # primary = full signal (D-16 rev. 2026-06-17)
    n_surrogates: int = 1000,
    seed: int | None = 0,
    progress=None,
) -> tuple[list[ScreenRecord], dict[str, xr.DataArray]]:
    """Screening of the full cube systems × basins × leads. Gate per basin (D-13)."""
    cfg = cfg or C.load_config()
    systems = systems or list_systems(cfg)
    leads = leads or tuple(cfg.get("forecast", {}).get("analysis_leads", (1, 2, 3)))
    obs = load_obs_sst(cfg)
    records: list[ScreenRecord] = []
    masks: dict[str, xr.DataArray] = {}
    for system in systems:
        for lead in leads:
            for basin in basins:
                rec, mask = screen_combo(
                    system, basin, lead, obs, cfg,
                    detrend=detrend, n_surrogates=n_surrogates, seed=seed,
                )
                records.append(rec)
                masks[mask.name] = mask
                if progress:
                    progress(rec)
    return records, masks
