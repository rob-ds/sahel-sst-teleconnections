"""Cableado del cribado de SST (D-10) a los `processed` neutros (D-16).

`sst_skill.py` contiene la CIENCIA pura (ACC, significancia de campo Monte Carlo, MSSS)
sobre arrays `(time, space)`. Este módulo es el PUENTE a los datos reales: lee los
ficheros `data/processed/.../{sistema}_sst_lead{N}.nc` (media de ensemble, anomalías JAS
con deriva corregida, malla 1°) y la SST observada (OISST), recorta cada CUENCA, aplica el
detrend opcional (switch de análisis; **primario = señal completa**, detrend = suplemento de
atribución — D-16 rev. 2026-06-17) y produce un registro por **(sistema, cuenca, lead)**.

Decisión D-13: el gate es **por cuenca** (no AND de las tres) y se conserva el **conjunto
amplio** de combinaciones para el scatter fidelidad↔ACC. Por eso aquí NO se colapsa con
`select_systems` (que hace AND entre regiones): se llama a la ciencia por combinación y se
emite una tabla plana.

Además del gate (significancia de campo de la ACC punto-a-punto), se reporta un **skill
escalar continuo** por combinación para el eje X del scatter (D-13):
- `acc_index`  : ACC del índice de área (media cos-lat de la cuenca) — análogo Niño3.4.
- `msss_index` : MSSS/Murphy del mismo índice (amplitud+sesgo, refuerza la ACC).
"""
from __future__ import annotations

from dataclasses import dataclass, asdict

import numpy as np
import xarray as xr

from .. import config as C
from ..preprocess import pipeline as P
from . import sst_skill as S

BASINS = ("ETPAC", "ETATL", "MED")


# --------------------------------------------------------------------------- #
# IO: localizar y abrir la SST procesada de cada fuente
# --------------------------------------------------------------------------- #
def list_systems(cfg: dict | None = None) -> list[str]:
    """Sistemas con SST procesada (C3S + NorCPM1), excluyendo los vetados (config)."""
    cfg = cfg or C.load_config()
    proc = C.data_dir("processed", cfg)
    excl = set(cfg.get("forecast", {}).get("analysis_exclude", []))
    systems = sorted(p.name[: -len("_sst_lead1.nc")]
                     for p in (proc / "c3s").glob("*_sst_lead1.nc"))
    if (proc / "norcpm1" / "norcpm1_sst_lead1.nc").exists():
        systems.append("norcpm1")
    return [s for s in systems if s not in excl]


def sst_path(system: str, lead: int, cfg: dict | None = None):
    """Ruta del fichero SST procesado de un (sistema, lead)."""
    cfg = cfg or C.load_config()
    proc = C.data_dir("processed", cfg)
    sub = "norcpm1" if system == "norcpm1" else "c3s"
    return proc / sub / f"{system}_sst_lead{lead}.nc"


def load_sst(system: str, lead: int, cfg: dict | None = None) -> xr.DataArray:
    """SST media de ensemble (year, lat, lon) de un (sistema, lead)."""
    return xr.open_dataset(sst_path(system, lead, cfg))["sst"]


def load_obs_sst(cfg: dict | None = None) -> xr.DataArray:
    """SST observada (OISST) procesada (year, lat, lon)."""
    cfg = cfg or C.load_config()
    proc = C.data_dir("processed", cfg)
    return xr.open_dataset(proc / "obs" / "oisst_sst.nc")["sst"]


# --------------------------------------------------------------------------- #
# Recorte de cuenca y paso a (time, space)
# --------------------------------------------------------------------------- #
def basin_spec(cfg: dict, basin: str) -> dict:
    """{'box': [...], 'excludes': [...]} de una cuenca desde config.regions."""
    r = cfg["regions"][basin]
    return {"box": r["box"], "excludes": r.get("exclude")}


def crop_basin(da: xr.DataArray, spec: dict) -> xr.DataArray:
    """Recorta la caja de cuenca y enmascara (NaN) las sub-cajas excluidas (p.ej. Mar Negro)."""
    lon0, lon1, lat0, lat1 = spec["box"]
    sub = da.sel(lat=slice(lat0, lat1), lon=slice(lon0, lon1))
    for ex in (spec.get("excludes") or []):
        b = ex["box"]
        m = (sub.lon >= b[0]) & (sub.lon <= b[1]) & (sub.lat >= b[2]) & (sub.lat <= b[3])
        sub = sub.where(~m)
    return sub


def to_time_space(da: xr.DataArray, dim: str = "year") -> xr.DataArray:
    """(year, lat, lon) → (year, space) con MultiIndex (lat,lon) para reconstruir mapas."""
    return da.stack(space=("lat", "lon")).transpose(dim, "space")


# --------------------------------------------------------------------------- #
# Driver: un registro por (sistema, cuenca, lead)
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
    """Años y malla comunes (ambos 1° 1993-2016; recorte por la misma caja → mismas coords)."""
    yrs = np.intersect1d(h["year"].values, o["year"].values)
    return h.sel(year=yrs), o.sel(year=yrs)


def screen_combo(
    system: str,
    basin: str,
    lead: int,
    obs: xr.DataArray,
    cfg: dict,
    *,
    detrend: bool = False,  # primario = señal completa (D-16 rev. 2026-06-17)
    n_surrogates: int = 1000,
    seed: int | None = 0,
) -> tuple[ScreenRecord, xr.DataArray]:
    """Cribado de una combinación. Devuelve el registro y el mapa de máscara FDR (lat, lon)."""
    spec = basin_spec(cfg, basin)
    h = crop_basin(load_sst(system, lead, cfg), spec)
    o = crop_basin(obs, spec)
    h, o = _align(h, o)
    o = o.sel(lat=h["lat"], lon=h["lon"])             # coords idénticas tras el mismo recorte

    if detrend:                                        # switch de análisis (D-16), cada uno su tendencia
        h = P.linear_detrend(h)
        o = P.linear_detrend(o)

    hs = to_time_space(h)
    os_ = to_time_space(o)
    fs = S.acc_field_significance(
        hs.values, os_.values,
        level=float(cfg.get("teleconnection_metrics", {}).get("field_level", 95.0)),
        n_surrogates=n_surrogates, seed=seed,
    )

    # Skill escalar continuo (eje X del scatter D-13): índice de área cos-lat de la cuenca.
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
    # mapa FDR reconstruido a (lat, lon) para Fig F4
    mask = os_.isel(year=0).copy(data=fs.significant_mask_fdr).unstack("space")
    mask = mask.reset_coords(drop=True).rename(f"{system}_{basin}_lead{lead}")
    return rec, mask


def screen_all(
    cfg: dict | None = None,
    *,
    systems: list[str] | None = None,
    basins: tuple[str, ...] = BASINS,
    leads: tuple[int, ...] | None = None,
    detrend: bool = False,  # primario = señal completa (D-16 rev. 2026-06-17)
    n_surrogates: int = 1000,
    seed: int | None = 0,
    progress=None,
) -> tuple[list[ScreenRecord], dict[str, xr.DataArray]]:
    """Cribado del cubo completo sistemas × cuencas × leads. Gate por cuenca (D-13)."""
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
