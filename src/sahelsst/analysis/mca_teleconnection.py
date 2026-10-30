"""Wiring of the SST↔precip teleconnection MCA (D-12, option A) to the `processed` files.

`core/mca.py` and `core/regression.py` contain the pure SCIENCE (MCA SVD with D-1/D-5,
regression maps with significance D-2/D-4/D-6). This module is the BRIDGE: for each cell of the
cube (basin, lead) — OBS — or (system, basin, lead) — systems — it sets up the MCA between the
basin SST and the Sahel precip and returns the teleconnection block.

OPTION A (D-12): each case uses ITS OWN pair of expansion coefficients `U`/`V`; `U_obs` is never
imposed on model fields. For a system, `mca_cell(...)` runs its own MCA.

Conventions (D-16 rev. 2026-06-17, identical to D-10):
- SST enters in physical units (anomaly); precip is STANDARDIZED z-score per point.
- filtering: **PRIMARY = full signal** (unfiltered, no detrend); the interannual high-pass is
  discarded (acausal → operationally unrealizable) and the linear detrend is an **attribution
  supplement**. Safeguard: `trend_corr` measures whether the leading mode is the trend (see
  below).
- mode sign (D-5) anchored to the basin SST area index → U>0 = warm basin.
- years 1993–2016, 1° grid, columns with NaN removed (`core/masking`).

Maps returned per cell (mode 1 and 2):
- `sst_homog`  : SST regressed onto U  (basin pattern; verification).
- `precip_het` : precip regressed onto U (BEACON/footprint — rainfall response to the SST mode).
- coupling scalars (M2): `scf`, `r_uv`.
Each regression map includes its significance (permutation + FDR).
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
# Precip IO (the SST one is reused from screening.py)
# --------------------------------------------------------------------------- #
def load_precip(system: str, lead: int, cfg: dict | None = None) -> xr.DataArray:
    """Ensemble-mean precip (year, lat, lon) of a (system, lead)."""
    cfg = cfg or C.load_config()
    proc = C.data_dir("processed", cfg)
    sub = "norcpm1" if system == "norcpm1" else "c3s"
    return xr.open_dataset(proc / sub / f"{system}_tp_lead{lead}.nc")["tp"]


def load_obs_precip(cfg: dict | None = None) -> xr.DataArray:
    """Processed observed precip (GPCC) (year, lat, lon)."""
    cfg = cfg or C.load_config()
    proc = C.data_dir("processed", cfg)
    return xr.open_dataset(proc / "obs" / "gpcc_tp.nc")["tp"]


# --------------------------------------------------------------------------- #
# Preparation of a basin/Sahel field → (time, space) ready for the MCA
# --------------------------------------------------------------------------- #
def _prep_field(da: xr.DataArray, spec: dict, *, detrend: bool, standardize: bool):
    """Crops box, optional detrend, optional standardization, → (stacked DataArray)."""
    sub = SC.crop_basin(da, spec)
    if detrend:
        sub = P.linear_detrend(sub)
    if standardize:
        sub, _ = P.standardize_precip(sub)         # z-score per point (precip only, D-16)
        # near-zero variance points (e.g. Sahara, precip≈0) → inf; set to NaN so `drop_nan_columns`
        # removes them (regression is impossible where there is no variability).
        sub = sub.where(np.isfinite(sub))
    return SC.to_time_space(sub)                    # (year, space) with MultiIndex


@dataclass
class TeleconnectionCell:
    """Teleconnection block of a (basin, lead) cell [× system]."""

    system: str
    basin: str
    lead: int
    detrend: bool
    # per mode (index 0 = mode 1, index 1 = mode 2)
    u: np.ndarray                  # (mode, year)
    v: np.ndarray                  # (mode, year)
    scf: np.ndarray                # (mode,)
    r_uv: np.ndarray               # (mode,)  corr(U,V) -> M2
    sign: np.ndarray               # (mode,)
    trend_corr_u: np.ndarray       # (mode,)  corr(U, linear ramp) -> D-16 safeguard
    trend_corr_v: np.ndarray       # (mode,)  corr(V, linear ramp)
    sst_homog: xr.DataArray        # (mode, lat, lon) slope; .significant separate
    precip_het: xr.DataArray       # (mode, lat, lon) BEACON
    sst_homog_sig: xr.DataArray    # (mode, lat, lon) slope masked by significance
    precip_het_sig: xr.DataArray   # (mode, lat, lon)


def _unstack_like(template_stacked: xr.DataArray, values_2d: np.ndarray,
                  valid_mask: np.ndarray, name: str) -> xr.DataArray:
    """(mode, n_valid) → (mode, lat, lon) reusing the template's space MultiIndex."""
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
    detrend: bool = False,   # primary = full signal (D-16 rev. 2026-06-17)
    n_permutations: int = 1000,
    seed: int | None = 0,
) -> TeleconnectionCell:
    """MCA of one cell (option A). `system='obs'` uses OISST/GPCC; otherwise the system."""
    cfg = cfg or C.load_config()
    sst_spec = SC.basin_spec(cfg, basin)
    sahel_spec = SC.basin_spec(cfg, "SAHEL")

    if system == "obs":
        sst_da = sst_obs if sst_obs is not None else SC.load_obs_sst(cfg)
        pcp_da = precip_obs if precip_obs is not None else load_obs_precip(cfg)
    else:
        sst_da = SC.load_sst(system, lead, cfg)
        pcp_da = load_precip(system, lead, cfg)

    # Basin SST (physical units) and Sahel precip (standardized) → (year, space)
    y_st = _prep_field(sst_da, sst_spec, detrend=detrend, standardize=False)
    z_st = _prep_field(pcp_da, sahel_spec, detrend=detrend, standardize=True)

    # common years
    yrs = np.intersect1d(y_st["year"].values, z_st["year"].values)
    y_st = y_st.sel(year=yrs); z_st = z_st.sel(year=yrs)

    # valid columns (ocean for SST; Sahel land for precip)
    y_valid_arr, y_mask = MK.drop_nan_columns(y_st.values)    # (time, ny)
    z_valid_arr, z_mask = MK.drop_nan_columns(z_st.values)    # (time, nz)

    # sign anchor (D-5): cos-lat area index of the basin SST
    sst_for_idx = SC.crop_basin(sst_da, sst_spec)
    if detrend:
        sst_for_idx = P.linear_detrend(sst_for_idx)
    sst_idx = P.region_mean(sst_for_idx, sst_spec["box"], sst_spec.get("excludes"))
    sst_idx = sst_idx.sel(year=yrs).values

    # centred linear ramp for the trend-contamination diagnostic (D-16)
    ramp = np.arange(len(yrs), dtype=float)
    ramp = ramp - ramp.mean()

    # REGRESSION fields over a LARGER domain (2026-06-17): U/V come from the MCA box, but the
    # maps are regressed over a wide domain (MCA box = dotted). M1 stays over SAHEL.
    rd = cfg["regression_domains"]
    sst_reg_spec = {"box": rd["sst"][basin], "excludes": None}
    pcp_reg_spec = {"box": rd["precip"]["box"], "excludes": None}
    yreg_st = _prep_field(sst_da, sst_reg_spec, detrend=detrend, standardize=False).sel(year=yrs)
    zreg_st = _prep_field(pcp_da, pcp_reg_spec, detrend=detrend, standardize=True).sel(year=yrs)
    yreg_arr, yreg_mask = MK.drop_nan_columns(yreg_st.values)
    zreg_arr, zreg_mask = MK.drop_nan_columns(zreg_st.values)

    us, vs, scfs, ruvs, signs = [], [], [], [], []
    tcu, tcv = [], []              # corr(U/V, ramp) -> safeguard
    sst_h, pcp_h = [], []          # slopes (mode, n_valid) over the regression domain
    sst_hs, pcp_hs = [], []        # significant slopes
    for m in MODES:
        res = mca_svd(y_valid_arr.T, z_valid_arr.T, mode=m, sign_reference=sst_idx)
        us.append(res.u); vs.append(res.v); scfs.append(res.scf); signs.append(res.sign)
        ruvs.append(float(np.corrcoef(res.u, res.v)[0, 1]))
        tcu.append(float(np.corrcoef(res.u, ramp)[0, 1]))
        tcv.append(float(np.corrcoef(res.v, ramp)[0, 1]))
        # regressions of the LARGE fields onto U (mode m), with significance (permut + FDR)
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
# M4: year bootstrap (uniform obs + systems). LIGHT version of mode 1
# (no permutation significance) for the resampling loop.
# --------------------------------------------------------------------------- #
def _uv_mode1(y: np.ndarray, z: np.ndarray, sidx: np.ndarray):
    """U, V of MCA mode 1 (y,z = time×space_valid), sign anchored to `sidx` (time,)."""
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
    """Regression slopes of each column of `field` (time×space) onto `u` (time,)."""
    uc = u - u.mean()
    fc = field - field.mean(axis=0, keepdims=True)
    return (uc @ fc) / (uc @ uc)


def _cell_fields(sst_da, pcp_da, cfg, basin, *, detrend):
    """Prepped arrays (numpy) for MCA+regression of one source: SST box, Sahel precip,
    W. Africa precip (with lat/lon for weights/cropping) and basin SST index (sign)."""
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
    """YEAR bootstrap (paired obs↔system) of the cell metrics (mode 1).

    Returns {metric: ndarray(n_boot)} for m1_response (congruence@Sahel),
    m1_structure (pattern-corr@WAfrica), acc_index (corr of SST indices) and r_uv.
    Uniform: obs and system share the 24 years (same resampling).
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

    # MCA: fixed valid columns (they do not depend on the year)
    ys = _sel(sys, "y_box").values; zs = _sel(sys, "z_box").values
    yo = _sel(obs, "y_box").values; zo = _sel(obs, "z_box").values
    ys, msy = MK.drop_nan_columns(ys); zs, msz = MK.drop_nan_columns(zs)
    yo, moy = MK.drop_nan_columns(yo); zo, moz = MK.drop_nan_columns(zo)
    sidx_s = _sel(sys, "sidx").values; sidx_o = _sel(obs, "sidx").values

    # footprint (W. Africa precip): common points obs∩system (fixed validity)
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
