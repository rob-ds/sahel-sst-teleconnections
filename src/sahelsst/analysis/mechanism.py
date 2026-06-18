"""Paso B — faceta MECANÍSTICA de M1 (D-12). Circulación regresada sobre U (modo 1 SST).

Cierra la fidelidad de M1 por el lado dinámico: ¿reproduce el sistema la RESPUESTA de circulación
de gran escala a su propio modo de SST? Por cuenca, en los sectores pre-registrados
(`config.mechanism_sectors`), se regresan campos derivados sobre el coeficiente de expansión
U del modo 1 (opción A: cada fuente con su propio U) y se compara obs (ERA5) vs sistema con
congruencia ponderada (signo+amplitud) y correlación de patrón (estructura).

Campos por cuenca:
- ETPAC: χ200 (vpot200, Walker/overturning) + viento divergente 200 (divwind200, vector) + mslp.
- ETATL: flujo de humedad 850 (uvq850 = u·q, v·q, vector) + mslp.
- MED  : transporte meridional de humedad (vq850 = v·q) + q850 + mslp.

χ200 y el viento divergente se derivan con armónicos esféricos (`windspharm`) sobre el campo
GLOBAL y se recortan al sector después. El resto son productos/lecturas directas.

Obs de circulación = ERA5 (sin lead; 1993-2016). Sistemas = su propio campo al lead dado.
Pesos de congruencia: w = cos(lat)·|patrón_obs| (vectores: amplitud = |(px,py)_obs|).
"""
from __future__ import annotations

import numpy as np
import xarray as xr

from .. import config as C
from ..core import masking as MK
from ..core import regression as RG
from . import screening as SC
from . import mca_teleconnection as MT
from . import metrics as MM

VECTOR_FIELDS = {"divwind200", "uvq850"}      # los demás campos son escalares
_CIRC_VARS = {"u_200": "u", "v_200": "v", "u_850": "u", "v_850": "v",
              "q_850": "q", "msl": "msl"}
# variables crudas (ficheros processed) que requiere cada campo derivado
FIELD_VARS = {"vpot200": ("u_200", "v_200"), "divwind200": ("u_200", "v_200"),
              "mslp": ("msl",), "uvq850": ("u_850", "v_850", "q_850"),
              "vq850": ("v_850", "q_850"), "q850": ("q_850",)}


def missing_vars(system: str, lead: int, basin: str, cfg: dict) -> list[str]:
    """Variables crudas que faltan para evaluar el mecanismo de `basin` en este sistema.

    p.ej. ncep_s2 no tiene q_850 → ETATL/MED no evaluables (ETPAC sí). Obs (ERA5) completo.
    """
    proc = C.data_dir("processed", cfg)
    sub = "norcpm1" if system == "norcpm1" else "c3s"
    _, fields = _sector(cfg, basin)
    need = {v for f in fields for v in FIELD_VARS[f]}
    return sorted(v for v in need
                  if not (proc / sub / f"{system}_{v}_lead{lead}.nc").exists())


# --------------------------------------------------------------------------- #
# IO de circulación (sistemas: por lead; obs: ERA5 sin lead)
# --------------------------------------------------------------------------- #
def load_circ(system: str, lead: int, var: str, cfg: dict) -> xr.DataArray:
    """Campo de circulación de un (sistema, lead): u_200,v_200,u_850,v_850,q_850,msl."""
    proc = C.data_dir("processed", cfg)
    sub = "norcpm1" if system == "norcpm1" else "c3s"
    da = xr.open_dataset(proc / sub / f"{system}_{var}_lead{lead}.nc")[_CIRC_VARS[var]]
    return da.squeeze(drop=True)


def load_obs_circ(var: str, cfg: dict) -> xr.DataArray:
    """Campo de circulación observada (ERA5, sin lead)."""
    proc = C.data_dir("processed", cfg)
    da = xr.open_dataset(proc / "era5" / f"era5_{var}.nc")[_CIRC_VARS[var]]
    return da.squeeze(drop=True)


def _source(system: str, lead: int, cfg: dict):
    """Closure var→DataArray global para obs (ERA5) o un sistema."""
    if system == "obs":
        return lambda var: load_obs_circ(var, cfg)
    return lambda var: load_circ(system, lead, var, cfg)


# --------------------------------------------------------------------------- #
# Campos derivados (GLOBAL; se recortan al sector después)
# --------------------------------------------------------------------------- #
def _vw(u: xr.DataArray, v: xr.DataArray):
    from windspharm.xarray import VectorWind
    return VectorWind(u, v)


def build_field(name: str, src):
    """Campo escalar (year,lat,lon) o tupla (fx,fy) si es vector, desde la fuente `src`."""
    if name == "vpot200":
        # windspharm devuelve lat descendente (N→S); re-ordenar para que case con `crop_basin`.
        return _vw(src("u_200"), src("v_200")).velocitypotential().sortby("lat")
    if name == "divwind200":
        uchi, vchi = _vw(src("u_200"), src("v_200")).irrotationalcomponent()
        return uchi.sortby("lat"), vchi.sortby("lat")
    if name == "mslp":
        return src("msl")
    if name == "uvq850":
        return src("u_850") * src("q_850"), src("v_850") * src("q_850")
    if name == "vq850":
        return src("v_850") * src("q_850")
    if name == "q850":
        return src("q_850")
    raise ValueError(f"campo de mecanismo desconocido: {name!r}")


# --------------------------------------------------------------------------- #
# U del modo 1 (opción A) — reutiliza la cocina del MCA
# --------------------------------------------------------------------------- #
def mode1_u(sst_da, pcp_da, cfg, basin, *, detrend=False):
    """(years, U) del modo 1 del MCA SST(cuenca)↔precip(Sahel), signo anclado a SST de cuenca."""
    d = MT._cell_fields(sst_da, pcp_da, cfg, basin, detrend=detrend)
    y, _ = MK.drop_nan_columns(d["y_box"].values)
    z, _ = MK.drop_nan_columns(d["z_box"].values)
    u, _ = MT._uv_mode1(y, z, d["sidx"].values)
    return d["years"], u


# --------------------------------------------------------------------------- #
# Regresión de un campo sobre U dentro del sector
# --------------------------------------------------------------------------- #
def regress_on_u(field_da: xr.DataArray, u: np.ndarray, years, box, *,
                 sig: bool = False, n_permutations: int = 1000, seed: int = 0):
    """Recorta `box`, alinea `years`, regresa cada punto sobre U. Devuelve patrón (lat,lon).

    Con `sig=True` añade el patrón significativo (permutación+FDR) para figuras. Los campos de
    circulación son globales completos (sin NaN), así obs y sistema comparten malla 1:1.
    """
    spec = {"box": box, "excludes": None}
    sub = SC.crop_basin(field_da, spec).sel(year=years)
    st = SC.to_time_space(sub)                          # (year, space)
    arr, mask = MK.drop_nan_columns(st.values)
    if sig:
        rg = RG.regression_map(u, arr, n_permutations=n_permutations, seed=seed, fdr=True)
        slope = MK.restore_nan_columns(rg.slope[None, :], mask)[0]
        sgn = MK.restore_nan_columns(rg.significant[None, :], mask)[0]
        slope_da = st.isel(year=0).copy(data=slope).unstack("space").reset_coords(drop=True)
        sig_da = st.isel(year=0).copy(data=sgn).unstack("space").reset_coords(drop=True)
        return slope_da.rename("slope"), sig_da.rename("significant")
    slope = MT._slopes_np(u, arr)
    full = MK.restore_nan_columns(slope[None, :], mask)[0]
    slope_da = st.isel(year=0).copy(data=full).unstack("space").reset_coords(drop=True)
    return slope_da.rename("slope")


def _field_vectors(name, src, u, years, box):
    """Patrón(es) de regresión apilados a (space,) + lat por punto, para la congruencia."""
    fld = build_field(name, src)
    if name in VECTOR_FIELDS:
        fx, fy = fld
        px = regress_on_u(fx, u, years, box)
        py = regress_on_u(fy, u, years, box)
        lat = SC.to_time_space(SC.crop_basin(fx, {"box": box, "excludes": None})
                               .sel(year=years[:1]))["lat"].values
        p = np.concatenate([px.stack(s=("lat", "lon")).values,
                            py.stack(s=("lat", "lon")).values])
        latv = np.concatenate([lat, lat])
        return p, latv
    p = regress_on_u(fld, u, years, box)
    stp = p.stack(s=("lat", "lon"))
    return stp.values, stp["lat"].values


def _sector(cfg, basin):
    s = cfg["teleconnection_metrics"]["mechanism_sectors"][basin]
    return s["box"], s["fields"]


def source_patterns(system, basin, lead, *, cfg, sst_da, precip_da, detrend=False) -> dict:
    """Patrones de regresión (campo→U_modo1) de UNA fuente en el sector de la cuenca.

    Devuelve {field: (p, lat)} con p apilado a (space,) y lat por punto. Para obs (ERA5)
    pasar system='obs'; el resultado NO depende del sistema/lead → cachear por cuenca.
    """
    box, fields = _sector(cfg, basin)
    yrs, u = mode1_u(sst_da, precip_da, cfg, basin, detrend=detrend)
    src = _source(system, lead, cfg)
    return {f: _field_vectors(f, src, u, yrs, box) for f in fields}


def compare_patterns(obs_pats: dict, sys_pats: dict, fields) -> dict:
    """Congruencia (signo+amplitud) y corr de patrón (estructura) obs↔sistema por campo."""
    out = {}
    congrs, pcorrs = [], []
    for f in fields:
        po, lat = obs_pats[f]
        ps, _ = sys_pats[f]
        # algunos modelos enmascaran 850 hPa bajo superficie (terreno alto) → NaN; comparar
        # solo en puntos finitos comunes obs∩sistema.
        m = np.isfinite(po) & np.isfinite(ps)
        po, ps, lat = po[m], ps[m], lat[m]
        w = np.cos(np.deg2rad(lat)) * np.abs(po)
        cg = MM.weighted_congruence(po, ps, w)
        pc = MM.weighted_pattern_corr(po, ps, w)
        out[f"{f}_congr"] = cg
        out[f"{f}_pcorr"] = pc
        congrs.append(cg); pcorrs.append(pc)
    out["mech_congruence"] = float(np.mean(congrs))
    out["mech_pcorr"] = float(np.mean(pcorrs))
    out["fields"] = "|".join(fields)
    return out


def mechanism_cell(system, basin, lead, *, cfg=None, sst_obs=None, precip_obs=None,
                   detrend=False, obs_pats: dict | None = None) -> dict:
    """Congruencia/corr mecanística obs(ERA5)↔sistema por campo + agregado, para una celda.

    Si `obs_pats` se pasa precomputado (por cuenca) se reutiliza (acelera el barrido).
    """
    cfg = cfg or C.load_config()
    sst_obs = sst_obs if sst_obs is not None else SC.load_obs_sst(cfg)
    precip_obs = precip_obs if precip_obs is not None else MT.load_obs_precip(cfg)
    _, fields = _sector(cfg, basin)
    if obs_pats is None:
        obs_pats = source_patterns("obs", basin, lead, cfg=cfg, sst_da=sst_obs,
                                   precip_da=precip_obs, detrend=detrend)
    sys_pats = source_patterns(system, basin, lead, cfg=cfg,
                               sst_da=SC.load_sst(system, lead, cfg),
                               precip_da=MT.load_precip(system, lead, cfg), detrend=detrend)
    out = {"system": system, "basin": basin, "lead": lead, "detrend": int(detrend)}
    out.update(compare_patterns(obs_pats, sys_pats, fields))
    return out


# --------------------------------------------------------------------------- #
# Bootstrap de años (uniforme obs↔sistema) de la métrica de MECANISMO.
# windspharm/derivados se calculan UNA vez; el bucle solo re-regresa sobre U remuestreado.
# --------------------------------------------------------------------------- #
def _field_timeseries(name, src, years, box):
    """Campo de circulación crudo (year, space) en el sector + lat por punto.

    Vector (divwind200/uvq850) → las dos componentes concatenadas a lo largo de space.
    """
    fld = build_field(name, src)

    def _cs(da):
        sub = SC.crop_basin(da, {"box": box, "excludes": None}).sel(year=years)
        st = SC.to_time_space(sub)
        return st.values, st["lat"].values

    if name in VECTOR_FIELDS:
        fx, fy = fld
        ax, latx = _cs(fx); ay, laty = _cs(fy)
        return np.concatenate([ax, ay], axis=1), np.concatenate([latx, laty])
    return _cs(fld)


def bootstrap_mechanism(system, basin, lead, *, cfg=None, sst_obs=None, precip_obs=None,
                        detrend=False, n_boot=1000, seed=0) -> dict:
    """Bootstrap de AÑOS (uniforme obs↔sistema) de la congruencia/pcorr de mecanismo.

    Análogo a `mca_teleconnection.bootstrap_fidelity` (M4) pero para el mecanismo: remuestrea los
    años emparejado obs↔sistema, recomputa U(modo 1) de cada lado y re-regresa el campo de
    circulación (derivado una sola vez) sobre el U remuestreado. Devuelve
    {'mech_congruence': ndarray(n_boot), 'mech_pcorr': ndarray(n_boot)}.
    """
    cfg = cfg or C.load_config()
    sst_obs = sst_obs if sst_obs is not None else SC.load_obs_sst(cfg)
    precip_obs = precip_obs if precip_obs is not None else MT.load_obs_precip(cfg)
    box, fields = _sector(cfg, basin)
    name = fields[0]                                   # variable primaria única por cuenca

    # entradas del MCA (para U) de cada fuente y años comunes
    sys_cf = MT._cell_fields(SC.load_sst(system, lead, cfg), MT.load_precip(system, lead, cfg),
                             cfg, basin, detrend=detrend)
    obs_cf = MT._cell_fields(sst_obs, precip_obs, cfg, basin, detrend=detrend)
    yrs = np.intersect1d(sys_cf["years"], obs_cf["years"])
    ys, _ = MK.drop_nan_columns(sys_cf["y_box"].sel(year=yrs).values)
    zs, _ = MK.drop_nan_columns(sys_cf["z_box"].sel(year=yrs).values)
    yo, _ = MK.drop_nan_columns(obs_cf["y_box"].sel(year=yrs).values)
    zo, _ = MK.drop_nan_columns(obs_cf["z_box"].sel(year=yrs).values)
    sidx_s = sys_cf["sidx"].sel(year=yrs).values
    sidx_o = obs_cf["sidx"].sel(year=yrs).values

    # campos de circulación (year, space), derivados UNA vez; puntos finitos comunes obs∩sistema
    field_o, lat = _field_timeseries(name, _source("obs", lead, cfg), yrs, box)
    field_s, _ = _field_timeseries(name, _source(system, lead, cfg), yrs, box)
    common = np.isfinite(field_o).all(0) & np.isfinite(field_s).all(0)
    field_o = field_o[:, common]; field_s = field_s[:, common]
    cos = np.cos(np.deg2rad(lat[common]))

    rng = np.random.default_rng(seed)
    nyr = len(yrs)
    out = {"mech_congruence": np.full(n_boot, np.nan), "mech_pcorr": np.full(n_boot, np.nan)}
    for b in range(n_boot):
        idx = rng.integers(0, nyr, nyr)
        uo, _ = MT._uv_mode1(yo[idx], zo[idx], sidx_o[idx])
        us, _ = MT._uv_mode1(ys[idx], zs[idx], sidx_s[idx])
        po = MT._slopes_np(uo, field_o[idx])
        ps = MT._slopes_np(us, field_s[idx])
        w = cos * np.abs(po)
        out["mech_congruence"][b] = MM.weighted_congruence(po, ps, w)
        out["mech_pcorr"][b] = MM.weighted_pattern_corr(po, ps, w)
    return out
