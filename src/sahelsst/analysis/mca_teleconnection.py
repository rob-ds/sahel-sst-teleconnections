"""Cableado del MCA de teleconexión SST↔precip (D-12, opción A) a los `processed`.

`core/mca.py` y `core/regression.py` contienen la CIENCIA pura (SVD del MCA con D-1/D-5,
mapas de regresión con significación D-2/D-4/D-6). Este módulo es el PUENTE: por cada celda
del cubo (cuenca, lead) — OBS — o (sistema, cuenca, lead) — sistemas — monta el MCA entre la
SST de la cuenca y la precip del Sahel y devuelve el bloque de teleconexión.

OPCIÓN A (D-12): cada caso usa SU PROPIO par de coeficientes de expansión `U`/`V`; nunca se
impone `U_obs` sobre campos de modelo. Para un sistema, `mca_cell(...)` corre su MCA propio.

Convenciones (D-16 rev. 2026-06-17, idénticas a D-10):
- SST entra en unidad física (anomalía); precip se ESTANDARIZA z-score por punto.
- filtrado: **PRIMARIO = señal completa** (sin filtrar, sin detrend); el high-pass interanual
  queda descartado (acausal → irrealizable operativamente) y el detrend lineal es **suplemento
  de atribución**. Salvaguarda: `trend_corr` mide si el modo líder es la tendencia (ver abajo).
- signo del modo (D-5) anclado al índice de área de SST de la cuenca → U>0 = cuenca cálida.
- años 1993–2016, malla 1°, columnas con NaN fuera (`core/masking`).

Mapas devueltos por celda (mode 1 y 2):
- `sst_homog`  : SST regresada sobre U  (patrón de cuenca; verificación).
- `precip_het` : precip regresada sobre U (FARO/footprint — respuesta de lluvia al modo SST).
- escalares de acoplamiento (M2): `scf`, `r_uv`.
Cada mapa de regresión incluye su significación (permutación + FDR).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import xarray as xr

from .. import config as C
from ..core.mca import mca as mca_svd
from ..core import masking as MK
from ..core import regression as RG
from ..preprocess import pipeline as P
from . import screening as SC

MODES = (1, 2)


# --------------------------------------------------------------------------- #
# IO de precip (la de SST la reutilizamos de screening.py)
# --------------------------------------------------------------------------- #
def load_precip(system: str, lead: int, cfg: dict | None = None) -> xr.DataArray:
    """Precip media de ensemble (year, lat, lon) de un (sistema, lead)."""
    cfg = cfg or C.load_config()
    proc = C.data_dir("processed", cfg)
    sub = "norcpm1" if system == "norcpm1" else "c3s"
    return xr.open_dataset(proc / sub / f"{system}_tp_lead{lead}.nc")["tp"]


def load_obs_precip(cfg: dict | None = None) -> xr.DataArray:
    """Precip observada (GPCC) procesada (year, lat, lon)."""
    cfg = cfg or C.load_config()
    proc = C.data_dir("processed", cfg)
    return xr.open_dataset(proc / "obs" / "gpcc_tp.nc")["tp"]


# --------------------------------------------------------------------------- #
# Preparación de un campo de cuenca/Sahel → (time, space) listo para el MCA
# --------------------------------------------------------------------------- #
def _prep_field(da: xr.DataArray, spec: dict, *, detrend: bool, standardize: bool):
    """Recorta caja, detrend opcional, estandariza opcional, → (stacked DataArray)."""
    sub = SC.crop_basin(da, spec)
    if detrend:
        sub = P.linear_detrend(sub)
    if standardize:
        sub, _ = P.standardize_precip(sub)         # z-score por punto (solo precip, D-16)
        # puntos de varianza ~0 (p.ej. Sáhara, precip≈0) → inf; a NaN para que `drop_nan_columns`
        # los elimine (no se puede regresar donde no hay variabilidad).
        sub = sub.where(np.isfinite(sub))
    return SC.to_time_space(sub)                    # (year, space) con MultiIndex


@dataclass
class TeleconnectionCell:
    """Bloque de teleconexión de una celda (cuenca, lead) [× sistema]."""

    system: str
    basin: str
    lead: int
    detrend: bool
    # por modo (índice 0 = modo 1, índice 1 = modo 2)
    u: np.ndarray                  # (mode, year)
    v: np.ndarray                  # (mode, year)
    scf: np.ndarray                # (mode,)
    r_uv: np.ndarray               # (mode,)  corr(U,V) -> M2
    sign: np.ndarray               # (mode,)
    trend_corr_u: np.ndarray       # (mode,)  corr(U, rampa lineal) -> salvaguarda D-16
    trend_corr_v: np.ndarray       # (mode,)  corr(V, rampa lineal)
    sst_homog: xr.DataArray        # (mode, lat, lon) pendiente; .significant aparte
    precip_het: xr.DataArray       # (mode, lat, lon) FARO
    sst_homog_sig: xr.DataArray    # (mode, lat, lon) pendiente enmascarada por significación
    precip_het_sig: xr.DataArray   # (mode, lat, lon)


def _unstack_like(template_stacked: xr.DataArray, values_2d: np.ndarray,
                  valid_mask: np.ndarray, name: str) -> xr.DataArray:
    """(mode, n_valid) → (mode, lat, lon) reusando el MultiIndex space del template."""
    full = MK.restore_nan_columns(values_2d, valid_mask)      # (mode, space)
    da = xr.DataArray(full, dims=("mode", "space"),
                      coords={"mode": list(MODES), "space": template_stacked["space"]})
    return da.unstack("space").rename(name)


def mca_cell(
    system: str,
    basin: str,
    lead: int,
    *,
    cfg: dict | None = None,
    sst_obs: xr.DataArray | None = None,
    precip_obs: xr.DataArray | None = None,
    detrend: bool = False,   # primario = señal completa (D-16 rev. 2026-06-17)
    n_permutations: int = 1000,
    seed: int | None = 0,
) -> TeleconnectionCell:
    """MCA de una celda (opción A). `system='obs'` usa OISST/GPCC; resto usa el sistema."""
    cfg = cfg or C.load_config()
    sst_spec = SC.basin_spec(cfg, basin)
    sahel_spec = SC.basin_spec(cfg, "SAHEL")

    if system == "obs":
        sst_da = sst_obs if sst_obs is not None else SC.load_obs_sst(cfg)
        pcp_da = precip_obs if precip_obs is not None else load_obs_precip(cfg)
    else:
        sst_da = SC.load_sst(system, lead, cfg)
        pcp_da = load_precip(system, lead, cfg)

    # SST de cuenca (unidad física) y precip Sahel (estandarizada) → (year, space)
    y_st = _prep_field(sst_da, sst_spec, detrend=detrend, standardize=False)
    z_st = _prep_field(pcp_da, sahel_spec, detrend=detrend, standardize=True)

    # años comunes
    yrs = np.intersect1d(y_st["year"].values, z_st["year"].values)
    y_st = y_st.sel(year=yrs); z_st = z_st.sel(year=yrs)

    # columnas válidas (océano para SST; tierra-Sahel para precip)
    y_valid_arr, y_mask = MK.drop_nan_columns(y_st.values)    # (time, ny)
    z_valid_arr, z_mask = MK.drop_nan_columns(z_st.values)    # (time, nz)

    # ancla de signo (D-5): índice de área cos-lat de SST de la cuenca
    sst_for_idx = SC.crop_basin(sst_da, sst_spec)
    if detrend:
        sst_for_idx = P.linear_detrend(sst_for_idx)
    sst_idx = P.region_mean(sst_for_idx, sst_spec["box"], sst_spec.get("excludes"))
    sst_idx = sst_idx.sel(year=yrs).values

    # rampa lineal centrada para el diagnóstico de contaminación por tendencia (D-16)
    ramp = np.arange(len(yrs), dtype=float)
    ramp = ramp - ramp.mean()

    # Campos de REGRESIÓN sobre dominio MAYOR (2026-06-17): U/V salen de la caja del MCA, pero
    # los mapas se regresan sobre un dominio amplio (caja del MCA = dotted). M1 sigue sobre SAHEL.
    rd = cfg["regression_domains"]
    sst_reg_spec = {"box": rd["sst"][basin], "excludes": None}
    pcp_reg_spec = {"box": rd["precip"]["box"], "excludes": None}
    yreg_st = _prep_field(sst_da, sst_reg_spec, detrend=detrend, standardize=False).sel(year=yrs)
    zreg_st = _prep_field(pcp_da, pcp_reg_spec, detrend=detrend, standardize=True).sel(year=yrs)
    yreg_arr, yreg_mask = MK.drop_nan_columns(yreg_st.values)
    zreg_arr, zreg_mask = MK.drop_nan_columns(zreg_st.values)

    us, vs, scfs, ruvs, signs = [], [], [], [], []
    tcu, tcv = [], []              # corr(U/V, rampa) -> salvaguarda
    sst_h, pcp_h = [], []          # pendientes (mode, n_valid) sobre dominio de regresión
    sst_hs, pcp_hs = [], []        # pendientes significativas
    for m in MODES:
        res = mca_svd(y_valid_arr.T, z_valid_arr.T, mode=m, sign_reference=sst_idx)
        us.append(res.u); vs.append(res.v); scfs.append(res.scf); signs.append(res.sign)
        ruvs.append(float(np.corrcoef(res.u, res.v)[0, 1]))
        tcu.append(float(np.corrcoef(res.u, ramp)[0, 1]))
        tcv.append(float(np.corrcoef(res.v, ramp)[0, 1]))
        # regresiones de los campos GRANDES sobre U (mode m), con significación (permut + FDR)
        rg_sst = RG.regression_map(res.u, yreg_arr, n_permutations=n_permutations,
                                   seed=seed, fdr=True)
        rg_pcp = RG.regression_map(res.u, zreg_arr, n_permutations=n_permutations,
                                   seed=seed, fdr=True)
        sst_h.append(rg_sst.slope); sst_hs.append(rg_sst.significant)
        pcp_h.append(rg_pcp.slope); pcp_hs.append(rg_pcp.significant)

    sst_h = _unstack_like(yreg_st, np.vstack(sst_h), yreg_mask, "sst_homog")
    sst_hs = _unstack_like(yreg_st, np.vstack(sst_hs), yreg_mask, "sst_homog_sig")
    pcp_h = _unstack_like(zreg_st, np.vstack(pcp_h), zreg_mask, "precip_het")
    pcp_hs = _unstack_like(zreg_st, np.vstack(pcp_hs), zreg_mask, "precip_het_sig")

    return TeleconnectionCell(
        system=system, basin=basin, lead=lead, detrend=detrend,
        u=np.vstack(us), v=np.vstack(vs), scf=np.array(scfs),
        r_uv=np.array(ruvs), sign=np.array(signs),
        trend_corr_u=np.array(tcu), trend_corr_v=np.array(tcv),
        sst_homog=sst_h, precip_het=pcp_h,
        sst_homog_sig=sst_hs, precip_het_sig=pcp_hs,
    )


# --------------------------------------------------------------------------- #
# M4: bootstrap de años (uniforme obs + sistemas). Versión LIGERA del modo 1
# (sin significación de permutación) para el bucle de remuestreo.
# --------------------------------------------------------------------------- #
def _uv_mode1(y: np.ndarray, z: np.ndarray, sidx: np.ndarray):
    """U, V del modo 1 del MCA (y,z = time×space_valid), signo anclado a `sidx` (time,)."""
    nt = y.shape[0]
    c = (y.T @ z) / (nt - 1)
    left, _, right_t = np.linalg.svd(c, full_matrices=False)
    u = y @ left[:, 0]
    v = z @ right_t[0, :]
    u = u / u.std(ddof=1); v = v / v.std(ddof=1)
    if np.corrcoef(u, sidx)[0, 1] < 0:
        u, v = -u, -v
    return u, v


def _slopes_np(u: np.ndarray, field: np.ndarray) -> np.ndarray:
    """Pendientes de regresión de cada columna de `field` (time×space) sobre `u` (time,)."""
    uc = u - u.mean()
    fc = field - field.mean(axis=0, keepdims=True)
    return (uc @ fc) / (uc @ uc)


def _cell_fields(sst_da, pcp_da, cfg, basin, *, detrend):
    """Arrays prepped (numpy) para MCA+regresión de una fuente: SST caja, precip Sahel,
    precip África Occ. (con lat/lon para pesos/recorte) e índice de SST de cuenca (signo)."""
    sst_spec = SC.basin_spec(cfg, basin)
    sahel_spec = SC.basin_spec(cfg, "SAHEL")
    pcp_box = cfg["regression_domains"]["precip"]["box"]
    y_box = _prep_field(sst_da, sst_spec, detrend=detrend, standardize=False)
    z_box = _prep_field(pcp_da, sahel_spec, detrend=detrend, standardize=True)
    zreg = _prep_field(pcp_da, {"box": pcp_box, "excludes": None},
                       detrend=detrend, standardize=True)
    sfor = SC.crop_basin(sst_da, sst_spec)
    if detrend:
        sfor = P.linear_detrend(sfor)
    sidx = P.region_mean(sfor, sst_spec["box"], sst_spec.get("excludes"))
    return dict(y_box=y_box, z_box=z_box, zreg=zreg, sidx=sidx,
                years=y_box["year"].values)


def bootstrap_fidelity(
    system: str, basin: str, lead: int, *, cfg=None,
    sst_obs=None, precip_obs=None, detrend: bool = False,
    n_boot: int = 1000, seed: int | None = 0,
) -> dict:
    """Bootstrap de AÑOS (emparejado obs↔sistema) de las métricas de la celda (modo 1).

    Devuelve {métrica: ndarray(n_boot)} para m1_response (congruencia@Sahel),
    m1_structure (pattern-corr@ÁfrOcc), acc_index (corr de índices SST) y r_uv.
    Uniforme: obs y sistema comparten los 24 años (mismo remuestreo).
    """
    from . import metrics as MM
    cfg = cfg or C.load_config()
    sst_obs = sst_obs if sst_obs is not None else SC.load_obs_sst(cfg)
    precip_obs = precip_obs if precip_obs is not None else load_obs_precip(cfg)
    sys = _cell_fields(SC.load_sst(system, lead, cfg), load_precip(system, lead, cfg),
                       cfg, basin, detrend=detrend)
    obs = _cell_fields(sst_obs, precip_obs, cfg, basin, detrend=detrend)

    yrs = np.intersect1d(sys["years"], obs["years"])
    def _sel(d, key):
        return d[key].sel(year=yrs)

    # MCA: columnas válidas fijas (no dependen del año)
    ys = _sel(sys, "y_box").values; zs = _sel(sys, "z_box").values
    yo = _sel(obs, "y_box").values; zo = _sel(obs, "z_box").values
    ys, msy = MK.drop_nan_columns(ys); zs, msz = MK.drop_nan_columns(zs)
    yo, moy = MK.drop_nan_columns(yo); zo, moz = MK.drop_nan_columns(zo)
    sidx_s = _sel(sys, "sidx").values; sidx_o = _sel(obs, "sidx").values

    # footprint (precip África Occ.): puntos comunes obs∩sistema (validez fija)
    zr_s = _sel(sys, "zreg"); zr_o = _sel(obs, "zreg")
    common = np.isfinite(zr_s.values).all(0) & np.isfinite(zr_o.values).all(0)
    zr_s_v = zr_s.values[:, common]; zr_o_v = zr_o.values[:, common]
    lat = zr_s["lat"].values[common]
    lon = zr_s["lon"].values[common]
    cos = np.cos(np.deg2rad(lat))
    sah = cfg["regions"]["SAHEL"]["box"]
    in_sahel = (lon >= sah[0]) & (lon <= sah[1]) & (lat >= sah[2]) & (lat <= sah[3])

    rng = np.random.default_rng(seed)
    nyr = len(yrs)
    out = {k: np.full(n_boot, np.nan) for k in ("m1_response", "m1_structure",
                                                "acc_index", "r_uv")}
    for b in range(n_boot):
        idx = rng.integers(0, nyr, nyr)
        us, vs = _uv_mode1(ys[idx], zs[idx], sidx_s[idx])
        uo, _ = _uv_mode1(yo[idx], zo[idx], sidx_o[idx])
        fp_s = _slopes_np(us, zr_s_v[idx])
        fp_o = _slopes_np(uo, zr_o_v[idx])
        w = cos * np.abs(fp_o)
        out["m1_response"][b] = MM.weighted_congruence(
            fp_o[in_sahel], fp_s[in_sahel], w[in_sahel])
        out["m1_structure"][b] = MM.weighted_pattern_corr(fp_o, fp_s, w)
        out["acc_index"][b] = np.corrcoef(sidx_s[idx], sidx_o[idx])[0, 1]
        out["r_uv"][b] = np.corrcoef(us, vs)[0, 1]
    return out
