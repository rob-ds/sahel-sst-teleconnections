"""Step B — MECHANISTIC facet of M1. Circulation regressed onto U (SST mode 1).

Closes M1 fidelity on the dynamical side: does the system reproduce the large-scale circulation
RESPONSE to its own SST mode? Per basin, in the pre-registered sectors
(`config.mechanism_sectors`), derived fields are regressed onto the expansion coefficient U of
mode 1 (option A: each source with its own U) and obs (ERA5) vs system are compared with weighted
congruence (sign+amplitude) and pattern correlation (structure).

Two signatures per basin (no hierarchy; the synthesis uses the mean of both congruences):
- LARGE SCALE (`mechanism_sectors`): PAC χ200 (vpot200, Walker); ATL/MED moisture flux 850
  (uvq850 = u·q, v·q, vector).
- LOCAL (`mechanism_sectors_local`, response over the Sahel): PAC low-level mass convergence
  (conv850 = -∇·v₈₅₀); ATL pressure (mslp); MED moisture-flux convergence (mfc850 =
  -∇·(q·v)₈₅₀).

χ200 is derived with spherical harmonics (`windspharm`) on the GLOBAL field and cropped afterwards.
conv850/mfc850 use finite-difference DIVERGENCE (local operator) — windspharm does not work at
850 because the level falls underground over the Saharan massifs. The rest are direct products.

Circulation obs = ERA5 (no lead; 1993-2016). Systems = their own field at the given lead.
Congruence weights: w = cos(lat)·|pattern_obs| (vectors: amplitude = |(px,py)_obs|).
"""
from __future__ import annotations

import csv as _csv

import numpy as np
import xarray as xr

from .. import config as C
from ..core import masking as MK
from ..core import regression as RG
from ..preprocess import pipeline as P
from . import screening as SC
from . import mca_teleconnection as MT
from . import metrics as MM

VECTOR_FIELDS = {"divwind200", "uvq850", "uv850"}   # all other fields are scalar
_CIRC_VARS = {"u_200": "u", "v_200": "v", "u_850": "u", "v_850": "v",
              "q_850": "q", "msl": "msl", "qu_850": "qu", "qv_850": "qv",
              "ubar_850": "ubar", "vbar_850": "vbar", "qbar_850": "qbar"}  # mean state (03d)
# raw variables (processed files) required by each derived field
FIELD_VARS = {"vpot200": ("u_200", "v_200"), "divwind200": ("u_200", "v_200"),
              "mslp": ("msl",), "uvq850": ("qu_850", "qv_850"),
              "vq850": ("v_850", "q_850"), "q850": ("q_850",),
              "conv850": ("u_850", "v_850"), "mfc850": ("qu_850", "qv_850"),
              "uv850": ("u_850", "v_850"),   # low-level wind without q (attribution toggle)
              # moisture-budget decomposition (Held&Soden06/Seager10) of the local convergence:
              "mfc_thermo": ("ubar_850", "vbar_850", "q_850"),    # −∇·(V̄·δq)  thermodynamic
              "mfc_dynamic": ("qbar_850", "u_850", "v_850"),      # −∇·(q̄·δV)  dynamic
              "mfc_transient": ("u_850", "v_850", "q_850")}       # −∇·(δV·δq) transient/eddy
# uvq850/mfc850 use the OWN flux qu/qv (full field→anomaly, `03b_moisture_flux.py`), NOT u'·q'


def missing_vars(system: str, lead: int, basin: str, cfg: dict, local: bool = False) -> list[str]:
    """Raw variables missing to evaluate the mechanism of `basin` in this system.

    e.g. ncep_s2 has no q_850 → ATL/MED large scale and MED local (mfc850) not evaluable. Obs
    (ERA5) complete. `local=True` queries the local-response sector.
    """
    proc = C.data_dir("processed", cfg)
    sub = "norcpm1" if system == "norcpm1" else "c3s"
    _, fields = _sector(cfg, basin, local)
    need = {v for f in fields for v in FIELD_VARS[f]}
    return sorted(v for v in need
                  if not (proc / sub / f"{system}_{v}_lead{lead}.nc").exists())


# --------------------------------------------------------------------------- #
# Circulation IO (systems: per lead; obs: ERA5 no lead)
# --------------------------------------------------------------------------- #
def load_circ(system: str, lead: int, var: str, cfg: dict) -> xr.DataArray:
    """Circulation field of a (system, lead): u_200,v_200,u_850,v_850,q_850,msl."""
    proc = C.data_dir("processed", cfg)
    sub = "norcpm1" if system == "norcpm1" else "c3s"
    da = xr.open_dataset(proc / sub / f"{system}_{var}_lead{lead}.nc")[_CIRC_VARS[var]]
    return da.squeeze(drop=True)


def load_obs_circ(var: str, cfg: dict) -> xr.DataArray:
    """Observed circulation field (ERA5, no lead)."""
    proc = C.data_dir("processed", cfg)
    da = xr.open_dataset(proc / "era5" / f"era5_{var}.nc")[_CIRC_VARS[var]]
    return da.squeeze(drop=True)


def _source(system: str, lead: int, cfg: dict):
    """Closure var→global DataArray for obs (ERA5) or a system."""
    if system == "obs":
        return lambda var: load_obs_circ(var, cfg)
    return lambda var: load_circ(system, lead, var, cfg)


# --------------------------------------------------------------------------- #
# Derived fields (GLOBAL; cropped to the sector afterwards)
# --------------------------------------------------------------------------- #
def _vw(u: xr.DataArray, v: xr.DataArray):
    from windspharm.xarray import VectorWind
    return VectorWind(u, v)


_EARTH_R = 6.371e6      # Earth radius (m)


def _divergence(fx: xr.DataArray, fy: xr.DataArray) -> xr.DataArray:
    """Spherical horizontal divergence ∇·(fx,fy) by finite differences (no global harmonics).

    LOCAL operator → robust to NaN (only propagates to masked neighbours, which the downstream
    common-finite masking discards). For conv850/mfc850, where `windspharm` does NOT work because
    850 hPa falls underground over the Saharan massifs (Aïr, Tibesti, Ahaggar) inside the sector.
    The 1/a factor cancels in congruence/correlation (obs and system carry the same operator).
    """
    cos = np.cos(np.deg2rad(fx["lat"]))
    deg2rad = np.pi / 180.0
    dfx_dlon = fx.differentiate("lon") / deg2rad             # ∂/∂λ (per radian)
    dfycos_dlat = (fy * cos).differentiate("lat") / deg2rad  # ∂(fy·cosφ)/∂φ (per radian)
    return (dfx_dlon + dfycos_dlat) / (_EARTH_R * cos)


def build_field(name: str, src):
    """Scalar field (year,lat,lon) or tuple (fx,fy) if vector, from source `src`."""
    if name == "vpot200":
        # windspharm returns descending lat (N→S); re-sort to match `crop_basin`.
        return _vw(src("u_200"), src("v_200")).velocitypotential().sortby("lat")
    if name == "divwind200":
        uchi, vchi = _vw(src("u_200"), src("v_200")).irrotationalcomponent()
        return uchi.sortby("lat"), vchi.sortby("lat")
    if name == "mslp":
        return src("msl")
    if name == "uvq850":                               # OWN moisture flux (qu, qv): (uq)'
        return src("qu_850"), src("qv_850")
    if name == "uv850":                                # low-level wind WITHOUT q (toggle)
        return src("u_850"), src("v_850")
    if name == "vq850":
        return src("v_850") * src("q_850")
    if name == "q850":
        return src("q_850")
    if name == "conv850":                              # low-level mass convergence
        return -_divergence(src("u_850"), src("v_850"))
    if name == "mfc850":                               # convergence of the OWN moisture flux
        return -_divergence(src("qu_850"), src("qv_850"))
    if name == "mfc_thermo":                            # thermodynamic: −∇·(V̄·δq)
        qb = src("q_850")
        return -_divergence(src("ubar_850") * qb, src("vbar_850") * qb)
    if name == "mfc_dynamic":                           # dynamic: −∇·(q̄·δV)
        qbar = src("qbar_850")
        return -_divergence(qbar * src("u_850"), qbar * src("v_850"))
    if name == "mfc_transient":                         # transient/eddy: −∇·(δV·δq)
        qa = src("q_850")
        return -_divergence(src("u_850") * qa, src("v_850") * qa)
    raise ValueError(f"unknown mechanism field: {name!r}")


# --------------------------------------------------------------------------- #
# U of mode 1 (option A) — reuses the MCA machinery
# --------------------------------------------------------------------------- #
def mode1_u(sst_da, pcp_da, cfg, basin, *, detrend=False):
    """(years, U) of mode 1 of the MCA SST(basin)↔precip(Sahel), sign anchored to basin SST."""
    d = MT._cell_fields(sst_da, pcp_da, cfg, basin, detrend=detrend)
    y, _ = MK.drop_nan_columns(d["y_box"].values)
    z, _ = MK.drop_nan_columns(d["z_box"].values)
    u, _ = MT._uv_mode1(y, z, d["sidx"].values)
    return d["years"], u


# --------------------------------------------------------------------------- #
# Regression of a field onto U inside the sector
# --------------------------------------------------------------------------- #
def _sector_field(field_da: xr.DataArray, box, years, detrend: bool) -> xr.DataArray:
    """Crops `box` and selects `years`; with `detrend` removes the linear trend per point.

    The trend is removed over exactly the years that enter the regression, with the same
    `linear_detrend` applied to SST and precip on the MCA side, so a detrended run has no trend
    on either side of the regression (also inside the year bootstrap, where U is re-estimated on
    resampled years and is no longer orthogonal to a ramp).
    """
    sub = SC.crop_basin(field_da, {"box": box, "excludes": None}).sel(year=years)
    return P.linear_detrend(sub) if detrend else sub


def regress_on_u(field_da: xr.DataArray, u: np.ndarray, years, box, *,
                 sig: bool = False, n_permutations: int = 1000, seed: int = 0,
                 detrend: bool = False):
    """Crops `box`, aligns `years`, regresses each point onto U. Returns pattern (lat,lon).

    With `sig=True` adds the significant pattern (permutation+FDR) for figures. Circulation
    fields are fully global (no NaN), so obs and system share the grid 1:1. `detrend` must match
    the `detrend` used to compute U (see `_sector_field`).
    """
    st = SC.to_time_space(_sector_field(field_da, box, years, detrend))   # (year, space)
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


def _field_vectors(name, src, u, years, box, detrend=False):
    """Regression pattern(s) stacked to (space,) + lat per point, for the congruence."""
    fld = build_field(name, src)
    if name in VECTOR_FIELDS:
        fx, fy = fld
        px = regress_on_u(fx, u, years, box, detrend=detrend)
        py = regress_on_u(fy, u, years, box, detrend=detrend)
        lat = SC.to_time_space(SC.crop_basin(fx, {"box": box, "excludes": None})
                               .sel(year=years[:1]))["lat"].values
        p = np.concatenate([px.stack(s=("lat", "lon")).values,
                            py.stack(s=("lat", "lon")).values])
        latv = np.concatenate([lat, lat])
        return p, latv
    p = regress_on_u(fld, u, years, box, detrend=detrend)
    stp = p.stack(s=("lat", "lon"))
    return stp.values, stp["lat"].values


def _sector(cfg, basin, local=False):
    key = "mechanism_sectors_local" if local else "mechanism_sectors"
    s = cfg["teleconnection_metrics"][key][basin]
    return s["box"], s["fields"]


def source_patterns(system, basin, lead, *, cfg, sst_da, precip_da, detrend=False,
                    local=False, fields=None, box=None) -> dict:
    """Regression patterns (field→U_mode1) of ONE source in the basin's sector.

    Returns {field: (p, lat)} with p stacked to (space,) and lat per point. For obs (ERA5)
    pass system='obs'; the result does NOT depend on system/lead → cache per basin.
    `local=True` uses the local-response sector instead of the large-scale one. `fields`/`box`
    allow overriding the sector (e.g. toggle uvq850↔uv850 in the large-scale box).
    """
    b, f = _sector(cfg, basin, local)
    box = b if box is None else box
    fields = f if fields is None else fields
    yrs, u = mode1_u(sst_da, precip_da, cfg, basin, detrend=detrend)
    src = _source(system, lead, cfg)
    return {f: _field_vectors(f, src, u, yrs, box, detrend) for f in fields}


def compare_patterns(obs_pats: dict, sys_pats: dict, fields) -> dict:
    """Congruence (sign+amplitude) and pattern corr (structure) obs↔system per field."""
    out = {}
    congrs, pcorrs = [], []
    for f in fields:
        po, lat = obs_pats[f]
        ps, _ = sys_pats[f]
        # some models mask 850 hPa below the surface (high terrain) → NaN; compare
        # only at common finite points obs∩system.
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
    """Mechanistic congruence/corr obs(ERA5)↔system per field + aggregate, for one cell.

    If `obs_pats` is passed precomputed (per basin) it is reused (speeds up the sweep).
    `local=True` evaluates the local-response mechanism instead of the large-scale one.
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
# Year bootstrap (uniform obs↔system) of the MECHANISM metric.
# windspharm/derived fields are computed ONCE; the loop only re-regresses onto resampled U.
# --------------------------------------------------------------------------- #
def _field_timeseries(name, src, years, box, detrend=False):
    """Circulation field (year, space) in the sector + lat per point.

    Vector (divwind200/uvq850) → the two components concatenated along space. With `detrend`
    the field is detrended over `years` (the full sample) BEFORE any resampling, as the MCA
    inputs are.
    """
    fld = build_field(name, src)

    def _cs(da):
        st = SC.to_time_space(_sector_field(da, box, years, detrend))
        return st.values, st["lat"].values

    if name in VECTOR_FIELDS:
        fx, fy = fld
        ax, latx = _cs(fx); ay, laty = _cs(fy)
        return np.concatenate([ax, ay], axis=1), np.concatenate([latx, laty])
    return _cs(fld)


def bootstrap_mechanism(system, basin, lead, *, cfg=None, sst_obs=None, precip_obs=None,
                        detrend=False, n_boot=1000, seed=0, local=False) -> dict:
    """YEAR bootstrap (uniform obs↔system) of the mechanism congruence/pcorr.

    Analogous to `mca_teleconnection.bootstrap_fidelity` (M4) but for the mechanism: resamples
    the years paired obs↔system, recomputes U(mode 1) on each side and re-regresses the
    circulation field (derived only once) onto the resampled U. Returns
    {'mech_congruence': ndarray(n_boot), 'mech_pcorr': ndarray(n_boot)}.
    """
    cfg = cfg or C.load_config()
    sst_obs = sst_obs if sst_obs is not None else SC.load_obs_sst(cfg)
    precip_obs = precip_obs if precip_obs is not None else MT.load_obs_precip(cfg)
    box, fields = _sector(cfg, basin, local)
    name = fields[0]                                   # single variable per basin (large/local)

    # MCA inputs (for U) of each source and common years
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

    # circulation fields (year, space), derived ONCE; common finite points obs∩system
    field_o, lat = _field_timeseries(name, _source("obs", lead, cfg), yrs, box, detrend)
    field_s, _ = _field_timeseries(name, _source(system, lead, cfg), yrs, box, detrend)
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
    """Year bootstrap of the COMBINED metric (large scale + local) with SHARED resampling.

    Per replicate, resamples the years ONCE and computes BOTH signatures (large scale and local)
    on the SAME resampled U → hence mean and minimum per replicate (the robustness of min/mean is
    judged on its own distribution, not by a proxy "some signature crosses 0"). Returns
    arrays(n_boot) in {'large','local','mean','min'}. windspharm/finite differences are computed
    ONCE per signature.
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
        fo, lat = _field_timeseries(name, src_o, yrs, box, detrend)
        fs, _ = _field_timeseries(name, src_s, yrs, box, detrend)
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
# Reading the mechanism CSVs + COMBINED METRIC (mean of large scale + local)
# --------------------------------------------------------------------------- #
def read_mech_csv(cfg, *, detrend=False, local=False) -> dict:
    """Mechanism CSV (large scale or local) → {(system, basin, lead_str): row dict}."""
    scale = "_local" if local else ""
    suffix = "_detrend" if detrend else ""
    path = C.data_dir("interim", cfg) / "metrics" / f"mechanism{scale}{suffix}.csv"
    with open(path) as fh:
        return {(r["system"], r["basin"], r["lead"]): r for r in _csv.DictReader(fh)}


def combined_mechanism(cfg, *, detrend=False) -> dict:
    """JOINT mechanism metric = mean of the large-scale + local congruences per cell.

    No hierarchy between scales. Returns {(system, basin, lead_str): {'large','local','mean'}}.
    Only cells evaluable at BOTH scales (those that are not, e.g. ncep_s2 ATL/MED for lack of
    q850, stay out of the combined synthesis, as already happened with the large scale).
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
