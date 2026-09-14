"""Paso B — faceta MECANÍSTICA de M1 (D-12). Circulación regresada sobre U (modo 1 SST).

Cierra la fidelidad de M1 por el lado dinámico: ¿reproduce el sistema la RESPUESTA de circulación
de gran escala a su propio modo de SST? Por cuenca, en los sectores pre-registrados
(`config.mechanism_sectors`), se regresan campos derivados sobre el coeficiente de expansión
U del modo 1 (opción A: cada fuente con su propio U) y se compara obs (ERA5) vs sistema con
congruencia ponderada (signo+amplitud) y correlación de patrón (estructura).

Dos firmas por cuenca (sin jerarquía; la síntesis usa la media de ambas congruencias):
- GRAN ESCALA (`mechanism_sectors`): PAC χ200 (vpot200, Walker); ATL/MED flujo de humedad 850
  (uvq850 = u·q, v·q, vector).
- LOCAL (`mechanism_sectors_local`, respuesta sobre el Sahel): PAC convergencia de masa de bajo
  nivel (conv850 = -∇·v₈₅₀); ATL presión (mslp); MED convergencia de flujo de humedad (mfc850 =
  -∇·(q·v)₈₅₀).

χ200 se deriva con armónicos esféricos (`windspharm`) sobre el campo GLOBAL y se recorta después.
conv850/mfc850 usan DIVERGENCIA por diferencias finitas (operador local) — windspharm no sirve
en 850 porque el nivel cae bajo tierra sobre los macizos saharianos. El resto son productos directos.

Obs de circulación = ERA5 (sin lead; 1993-2016). Sistemas = su propio campo al lead dado.
Pesos de congruencia: w = cos(lat)·|patrón_obs| (vectores: amplitud = |(px,py)_obs|).
"""
from __future__ import annotations

import csv as _csv

import numpy as np
import xarray as xr

from .. import config as C
from ..core import masking as MK
from ..core import regression as RG
from . import screening as SC
from . import mca_teleconnection as MT
from . import metrics as MM

VECTOR_FIELDS = {"divwind200", "uvq850", "uv850"}   # los demás campos son escalares
_CIRC_VARS = {"u_200": "u", "v_200": "v", "u_850": "u", "v_850": "v",
              "q_850": "q", "msl": "msl", "qu_850": "qu", "qv_850": "qv",
              "ubar_850": "ubar", "vbar_850": "vbar", "qbar_850": "qbar"}  # estado medio (03d)
# variables crudas (ficheros processed) que requiere cada campo derivado
FIELD_VARS = {"vpot200": ("u_200", "v_200"), "divwind200": ("u_200", "v_200"),
              "mslp": ("msl",), "uvq850": ("qu_850", "qv_850"),
              "vq850": ("v_850", "q_850"), "q850": ("q_850",),
              "conv850": ("u_850", "v_850"), "mfc850": ("qu_850", "qv_850"),
              "uv850": ("u_850", "v_850"),   # viento de bajo nivel sin q (toggle de atribución)
              # descomposición del moisture budget (Held&Soden06/Seager10) de la convergencia local:
              "mfc_thermo": ("ubar_850", "vbar_850", "q_850"),    # −∇·(V̄·δq)  termodinámico
              "mfc_dynamic": ("qbar_850", "u_850", "v_850"),      # −∇·(q̄·δV)  dinámico
              "mfc_transient": ("u_850", "v_850", "q_850")}       # −∇·(δV·δq) transitorio/eddy
# uvq850/mfc850 usan el flujo PROPIO qu/qv (campo pleno→anomalía, `03b_moisture_flux.py`), NO u'·q'


def missing_vars(system: str, lead: int, basin: str, cfg: dict, local: bool = False) -> list[str]:
    """Variables crudas que faltan para evaluar el mecanismo de `basin` en este sistema.

    p.ej. ncep_s2 no tiene q_850 → ATL/MED gran escala y MED local (mfc850) no evaluables. Obs
    (ERA5) completo. `local=True` consulta el sector de respuesta local.
    """
    proc = C.data_dir("processed", cfg)
    sub = "norcpm1" if system == "norcpm1" else "c3s"
    _, fields = _sector(cfg, basin, local)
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


_EARTH_R = 6.371e6      # radio terrestre (m)


def _divergence(fx: xr.DataArray, fy: xr.DataArray) -> xr.DataArray:
    """Divergencia horizontal esférica ∇·(fx,fy) por diferencias finitas (sin armónicos globales).

    Operador LOCAL → robusto a NaN (solo propaga a vecinos enmascarados, que el enmascarado
    finito-común aguas abajo descarta). Para conv850/mfc850, donde `windspharm` NO sirve porque
    850 hPa cae bajo tierra sobre los macizos saharianos (Aïr, Tibesti, Ahaggar) dentro del sector.
    El factor 1/a se cancela en congruencia/correlación (obs y sistema llevan el mismo operador).
    """
    cos = np.cos(np.deg2rad(fx["lat"]))
    deg2rad = np.pi / 180.0
    dfx_dlon = fx.differentiate("lon") / deg2rad             # ∂/∂λ (por radián)
    dfycos_dlat = (fy * cos).differentiate("lat") / deg2rad  # ∂(fy·cosφ)/∂φ (por radián)
    return (dfx_dlon + dfycos_dlat) / (_EARTH_R * cos)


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
    if name == "uvq850":                               # flujo de humedad PROPIO (qu, qv): (uq)'
        return src("qu_850"), src("qv_850")
    if name == "uv850":                                # viento de bajo nivel SIN q (toggle)
        return src("u_850"), src("v_850")
    if name == "vq850":
        return src("v_850") * src("q_850")
    if name == "q850":
        return src("q_850")
    if name == "conv850":                              # convergencia de masa de bajo nivel
        return -_divergence(src("u_850"), src("v_850"))
    if name == "mfc850":                               # convergencia del flujo de humedad PROPIO
        return -_divergence(src("qu_850"), src("qv_850"))
    if name == "mfc_thermo":                            # termodinámico: −∇·(V̄·δq)
        qb = src("q_850")
        return -_divergence(src("ubar_850") * qb, src("vbar_850") * qb)
    if name == "mfc_dynamic":                           # dinámico: −∇·(q̄·δV)
        qbar = src("qbar_850")
        return -_divergence(qbar * src("u_850"), qbar * src("v_850"))
    if name == "mfc_transient":                         # transitorio/eddy: −∇·(δV·δq)
        qa = src("q_850")
        return -_divergence(src("u_850") * qa, src("v_850") * qa)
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


def _sector(cfg, basin, local=False):
    key = "mechanism_sectors_local" if local else "mechanism_sectors"
    s = cfg["teleconnection_metrics"][key][basin]
    return s["box"], s["fields"]


def source_patterns(system, basin, lead, *, cfg, sst_da, precip_da, detrend=False,
                    local=False, fields=None, box=None) -> dict:
    """Patrones de regresión (campo→U_modo1) de UNA fuente en el sector de la cuenca.

    Devuelve {field: (p, lat)} con p apilado a (space,) y lat por punto. Para obs (ERA5)
    pasar system='obs'; el resultado NO depende del sistema/lead → cachear por cuenca.
    `local=True` usa el sector de respuesta local en vez del de gran escala. `fields`/`box`
    permiten sobreescribir el sector (p.ej. toggle uvq850↔uv850 en la caja de gran escala).
    """
    b, f = _sector(cfg, basin, local)
    box = b if box is None else box
    fields = f if fields is None else fields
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
                   detrend=False, obs_pats: dict | None = None, local=False) -> dict:
    """Congruencia/corr mecanística obs(ERA5)↔sistema por campo + agregado, para una celda.

    Si `obs_pats` se pasa precomputado (por cuenca) se reutiliza (acelera el barrido).
    `local=True` evalúa el mecanismo de respuesta local en vez del de gran escala.
    """
    cfg = cfg or C.load_config()
    sst_obs = sst_obs if sst_obs is not None else SC.load_obs_sst(cfg)
    precip_obs = precip_obs if precip_obs is not None else MT.load_obs_precip(cfg)
    _, fields = _sector(cfg, basin, local)
    if obs_pats is None:
        obs_pats = source_patterns("obs", basin, lead, cfg=cfg, sst_da=sst_obs,
                                   precip_da=precip_obs, detrend=detrend, local=local)
    sys_pats = source_patterns(system, basin, lead, cfg=cfg,
                               sst_da=SC.load_sst(system, lead, cfg),
                               precip_da=MT.load_precip(system, lead, cfg), detrend=detrend,
                               local=local)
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
                        detrend=False, n_boot=1000, seed=0, local=False) -> dict:
    """Bootstrap de AÑOS (uniforme obs↔sistema) de la congruencia/pcorr de mecanismo.

    Análogo a `mca_teleconnection.bootstrap_fidelity` (M4) pero para el mecanismo: remuestrea los
    años emparejado obs↔sistema, recomputa U(modo 1) de cada lado y re-regresa el campo de
    circulación (derivado una sola vez) sobre el U remuestreado. Devuelve
    {'mech_congruence': ndarray(n_boot), 'mech_pcorr': ndarray(n_boot)}.
    """
    cfg = cfg or C.load_config()
    sst_obs = sst_obs if sst_obs is not None else SC.load_obs_sst(cfg)
    precip_obs = precip_obs if precip_obs is not None else MT.load_obs_precip(cfg)
    box, fields = _sector(cfg, basin, local)
    name = fields[0]                                   # variable única por cuenca (gran escala o local)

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


def bootstrap_mechanism_combined(system, basin, lead, *, cfg=None, sst_obs=None, precip_obs=None,
                                 detrend=False, n_boot=1000, seed=0) -> dict:
    """Bootstrap de años de la métrica COMBINADA (gran escala + local) con remuestreo COMPARTIDO.

    Por réplica remuestrea los años UNA vez y calcula AMBAS firmas (gran escala y local) sobre el
    MISMO U remuestreado → de ahí media y mínimo por réplica (la robustez de min/media se juzga sobre
    su propia distribución, no por un proxy "alguna firma cruza 0"). Devuelve arrays(n_boot) en
    {'large','local','mean','min'}. windspharm/diferencias finitas se calculan UNA vez por firma.
    """
    cfg = cfg or C.load_config()
    sst_obs = sst_obs if sst_obs is not None else SC.load_obs_sst(cfg)
    precip_obs = precip_obs if precip_obs is not None else MT.load_obs_precip(cfg)
    box_g, fields_g = _sector(cfg, basin, local=False)
    box_l, fields_l = _sector(cfg, basin, local=True)
    name_g, name_l = fields_g[0], fields_l[0]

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

    src_o, src_s = _source("obs", lead, cfg), _source(system, lead, cfg)

    def _prep(name, box):
        fo, lat = _field_timeseries(name, src_o, yrs, box)
        fs, _ = _field_timeseries(name, src_s, yrs, box)
        common = np.isfinite(fo).all(0) & np.isfinite(fs).all(0)
        return fo[:, common], fs[:, common], np.cos(np.deg2rad(lat[common]))

    fo_g, fs_g, cos_g = _prep(name_g, box_g)
    fo_l, fs_l, cos_l = _prep(name_l, box_l)

    def _cong(uo, us, idx, fo, fs, cos):
        po = MT._slopes_np(uo, fo[idx]); ps = MT._slopes_np(us, fs[idx])
        return MM.weighted_congruence(po, ps, cos * np.abs(po))

    rng = np.random.default_rng(seed); nyr = len(yrs)
    out = {k: np.full(n_boot, np.nan) for k in ("large", "local", "mean", "min")}
    for b in range(n_boot):
        idx = rng.integers(0, nyr, nyr)
        uo, _ = MT._uv_mode1(yo[idx], zo[idx], sidx_o[idx])
        us, _ = MT._uv_mode1(ys[idx], zs[idx], sidx_s[idx])
        cg = _cong(uo, us, idx, fo_g, fs_g, cos_g)
        cl = _cong(uo, us, idx, fo_l, fs_l, cos_l)
        out["large"][b] = cg; out["local"][b] = cl
        out["mean"][b] = 0.5 * (cg + cl); out["min"][b] = min(cg, cl)
    return out


# --------------------------------------------------------------------------- #
# Lectura de los CSV de mecanismo + MÉTRICA COMBINADA (media gran escala + local)
# --------------------------------------------------------------------------- #
def read_mech_csv(cfg, *, detrend=False, local=False) -> dict:
    """CSV de mecanismo (gran escala o local) → {(system, basin, lead_str): fila dict}."""
    scale = "_local" if local else ""
    suffix = "_detrend" if detrend else ""
    path = C.data_dir("interim", cfg) / "metrics" / f"mechanism{scale}{suffix}.csv"
    with open(path) as fh:
        return {(r["system"], r["basin"], r["lead"]): r for r in _csv.DictReader(fh)}


def combined_mechanism(cfg, *, detrend=False) -> dict:
    """Métrica de mecanismo CONJUNTA = media de las congruencias gran escala + local por celda.

    Sin jerarquía entre escalas. Devuelve {(system, basin, lead_str): {'large','local','mean'}}.
    Solo celdas evaluables en AMBAS escalas (las que no, p.ej. ncep_s2 ATL/MED por falta de q850,
    quedan fuera de la síntesis combinada, igual que ya ocurría con la gran escala).
    """
    big = read_mech_csv(cfg, detrend=detrend, local=False)
    loc = read_mech_csv(cfg, detrend=detrend, local=True)
    out = {}
    for k in set(big) & set(loc):
        lg = float(big[k]["mech_congruence"]); lc = float(loc[k]["mech_congruence"])
        out[k] = {"large": lg, "local": lc, "mean": 0.5 * (lg + lc), "min": min(lg, lc)}
    return out


# Cells legitimately absent from the combined mechanism: NCEP CFSv2 has no q850, so it has no local
# signature (and no moisture-flux large-scale signature). Any OTHER cell lost when metrics/bootstrap
# tables are joined with the mechanism tables is a data problem (stale keys, partial reruns) and
# must stop the script instead of silently shrinking a figure.
KNOWN_JOIN_EXCLUSIONS = frozenset({"ncep_s2"})


def _cell(k):
    s, b, l = k
    return str(s), str(b), str(int(float(l)))


def _keys(obj):
    """(system, basin, lead) keys from a DataFrame, a dict keyed by cells, or an iterable of cells."""
    if hasattr(obj, "columns"):
        return {_cell(k) for k in zip(obj["system"], obj["basin"], obj["lead"])}
    return {_cell(k) for k in obj}


def _report_lost(label, name, lost, known):
    grouped = {}
    for s, b, l in sorted(lost):
        grouped.setdefault((s, b), []).append(l)
    desc = "; ".join(f"{s} {b} L{','.join(v)}" for (s, b), v in grouped.items())
    bad = sorted(k for k in lost if k[0] not in known)
    print(f"  [join {'ERROR' if bad else 'warning'}] {label}: {len(lost)} cell(s) of "
          f"'{name}' dropped: {desc}")
    return bad


def check_join(kept, sources, *, label, known=KNOWN_JOIN_EXCLUSIONS):
    """Name every cell an inner join dropped; exit non-zero unless all drops are known exclusions.

    kept    : the join result (DataFrame, dict keyed by cells, or iterable of cells).
    sources : {input name: its cells} for every input of the join.
    """
    kept = _keys(kept)
    bad = []
    for name, src in sources.items():
        lost = _keys(src) - kept
        if lost:
            bad += _report_lost(label, name, lost, known)
    if bad:
        raise SystemExit(f"[join ERROR] {label}: {len(bad)} dropped cell(s) are not the known "
                         f"exclusion ({', '.join(sorted(known))}) -- stale or mismatched inputs")


def check_coverage(needed, available, *, label, name, known=KNOWN_JOIN_EXCLUSIONS):
    """Same contract for a lookup/left join: every needed cell must exist in `available`."""
    lost = _keys(needed) - _keys(available)
    if lost and _report_lost(label, name, lost, known):
        raise SystemExit(f"[join ERROR] {label}: cells missing from '{name}' -- stale or "
                         f"mismatched inputs")


def is_robust(lo):
    """Single definition of a robust cell: the whole 95% CI lies above zero (``lo > 0``).

    Every figure and table that marks robustness must use this. ``crosses_zero == 0`` is NOT
    equivalent: it also accepts robustly NEGATIVE cells (CI entirely below zero, i.e. the
    signature reproduced with the wrong sign). Accepts a scalar, a CSV string or an
    array/Series; missing values (None, "", NaN) are not robust.
    """
    if lo is None or (isinstance(lo, str) and not lo.strip()):
        return False
    a = np.asarray(lo, dtype=float)
    with np.errstate(invalid="ignore"):
        out = np.isfinite(a) & (a > 0)
    return bool(out) if out.ndim == 0 else out
