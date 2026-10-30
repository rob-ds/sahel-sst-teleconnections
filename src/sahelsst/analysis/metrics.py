"""Objective teleconnection metrics (D-12): M1 pattern fidelity, M2 coupling.

M1 (beacon): similarity of a system's precip footprint vs OBS, measured with the **congruence
coefficient** (UNCENTRED pattern correlation — captures shape and sign) as primary and the
CENTRED pattern correlation as secondary. Weights `w = cos(lat)·|Rg_obs|` (D-12): `|Rg_obs|`
acts as a SOFT mask (measures where the observed teleconnection acts, with no tunable box
edge) and cos(lat) weights area. Domain = SAHEL box ∩ valid points in OBS.

M2 (coupling) = rUV (=corr U,V) + SCF; they already come from the MCA (`mca_scalars*.csv`), here
they are only assembled. The central scatter (M3) crosses fidelity (M1) with SST skill (screening
ACC).
"""
from __future__ import annotations

import numpy as np
import xarray as xr


# --------------------------------------------------------------------------- #
# Numerical core: weighted congruence and pattern correlation
# --------------------------------------------------------------------------- #
def weighted_congruence(a: np.ndarray, b: np.ndarray, w: np.ndarray) -> float:
    """Weighted congruence coefficient (uncentred): Σwab / sqrt(Σwa²·Σwb²)."""
    a = np.asarray(a, float); b = np.asarray(b, float); w = np.asarray(w, float)
    num = np.sum(w * a * b)
    den = np.sqrt(np.sum(w * a * a) * np.sum(w * b * b))
    return float(num / den) if den > 0 else np.nan


def weighted_pattern_corr(a: np.ndarray, b: np.ndarray, w: np.ndarray) -> float:
    """Weighted pattern correlation (centred with the weighted mean)."""
    a = np.asarray(a, float); b = np.asarray(b, float); w = np.asarray(w, float)
    sw = np.sum(w)
    if sw <= 0:
        return np.nan
    am = a - np.sum(w * a) / sw
    bm = b - np.sum(w * b) / sw
    num = np.sum(w * am * bm)
    den = np.sqrt(np.sum(w * am * am) * np.sum(w * bm * bm))
    return float(num / den) if den > 0 else np.nan


# --------------------------------------------------------------------------- #
# M1: footprint fidelity over a domain (box)
# --------------------------------------------------------------------------- #
def footprint_fidelity(
    obs_fp: xr.DataArray,
    sys_fp: xr.DataArray,
    *,
    domain_box=None,
    weighting: str = "obs_magnitude",
    obs_sig: xr.DataArray | None = None,
) -> dict:
    """Fidelity (congruence + pattern-corr) of footprint `sys` vs `obs` (2-D lat,lon).

    Parameters
    ----------
    obs_fp, sys_fp
        Precip regression maps (lat, lon), same grid.
    domain_box
        [lon0, lon1, lat0, lat1] to crop (e.g. SAHEL box). None = whole domain.
    weighting
        'obs_magnitude' (primary, w=cos·|Rg_obs|) or 'obs_significance' (sensitivity, w=cos
        only at significant obs points; requires `obs_sig`).
    obs_sig
        Obs map masked by significance (finite where significant), for the
        'obs_significance' sensitivity.
    """
    a = obs_fp
    b = sys_fp
    if domain_box is not None:
        lon0, lon1, lat0, lat1 = domain_box
        sel = dict(lat=slice(lat0, lat1), lon=slice(lon0, lon1))
        a = a.sel(**sel); b = b.sel(**sel)
        if obs_sig is not None:
            obs_sig = obs_sig.sel(**sel)
    a, b = xr.align(a, b, join="inner")
    cos = np.cos(np.deg2rad(a["lat"]))
    cos2d = cos.broadcast_like(a)

    av = a.values.ravel(); bv = b.values.ravel(); wv = cos2d.values.ravel()
    if weighting == "obs_magnitude":
        wv = wv * np.abs(av)
    elif weighting == "obs_significance":
        if obs_sig is None:
            raise ValueError("weighting='obs_significance' requires obs_sig")
        sig = np.isfinite(obs_sig.values.ravel())
        wv = np.where(sig, wv, 0.0)
    else:
        raise ValueError(f"unknown weighting: {weighting}")

    # valid points: finite obs and sys and weight > 0
    ok = np.isfinite(av) & np.isfinite(bv) & np.isfinite(wv) & (wv > 0)
    av, bv, wv = av[ok], bv[ok], wv[ok]
    return {
        "congruence": weighted_congruence(av, bv, wv),
        "pattern_corr": weighted_pattern_corr(av, bv, wv),
        "n_points": int(ok.sum()),
    }
