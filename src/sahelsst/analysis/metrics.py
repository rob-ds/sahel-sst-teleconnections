"""Métricas objetivas de teleconexión (D-12): M1 fidelidad de patrón, M2 acoplamiento.

M1 (faro): similitud del footprint de precip de un sistema vs OBS, medida con el **coeficiente
de congruencia** (correlación de patrón SIN centrar — capta forma y signo) como primaria y la
correlación de patrón CENTRADA como secundaria. Pesos `w = cos(lat)·|Rg_obs|` (D-12): el
`|Rg_obs|` actúa de máscara SUAVE (se mide donde la teleconexión observada actúa, sin borde de
caja ajustable) y cos(lat) pondera área. Dominio = caja SAHEL ∩ puntos válidos en OBS.

M2 (acoplamiento) = rUV (=corr U,V) + SCF; ya salen del MCA (`mca_scalars*.csv`), aquí solo se
ensamblan. El scatter central (M3) cruza la fidelidad (M1) con el skill de SST (ACC del cribado).
"""
from __future__ import annotations

import numpy as np
import xarray as xr


# --------------------------------------------------------------------------- #
# Núcleo numérico: congruencia y correlación de patrón, ponderadas
# --------------------------------------------------------------------------- #
def weighted_congruence(a: np.ndarray, b: np.ndarray, w: np.ndarray) -> float:
    """Coeficiente de congruencia ponderado (sin centrar): Σwab / sqrt(Σwa²·Σwb²)."""
    a = np.asarray(a, float); b = np.asarray(b, float); w = np.asarray(w, float)
    num = np.sum(w * a * b)
    den = np.sqrt(np.sum(w * a * a) * np.sum(w * b * b))
    return float(num / den) if den > 0 else np.nan


def weighted_pattern_corr(a: np.ndarray, b: np.ndarray, w: np.ndarray) -> float:
    """Correlación de patrón ponderada (centrada con la media ponderada)."""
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
# M1: fidelidad del footprint sobre un dominio (caja)
# --------------------------------------------------------------------------- #
def footprint_fidelity(
    obs_fp: xr.DataArray,
    sys_fp: xr.DataArray,
    *,
    domain_box=None,
    weighting: str = "obs_magnitude",
    obs_sig: xr.DataArray | None = None,
) -> dict:
    """Fidelidad (congruencia + pattern-corr) del footprint `sys` vs `obs` (2-D lat,lon).

    Parameters
    ----------
    obs_fp, sys_fp
        Mapas de regresión de precip (lat, lon), misma malla.
    domain_box
        [lon0, lon1, lat0, lat1] para recortar (p.ej. caja SAHEL). None = todo el dominio.
    weighting
        'obs_magnitude' (primaria, w=cos·|Rg_obs|) o 'obs_significance' (sensibilidad, w=cos
        solo en puntos significativos de obs; requiere `obs_sig`).
    obs_sig
        Mapa de obs enmascarado por significación (finito donde significativo), para la
        sensibilidad 'obs_significance'.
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
            raise ValueError("weighting='obs_significance' requiere obs_sig")
        sig = np.isfinite(obs_sig.values.ravel())
        wv = np.where(sig, wv, 0.0)
    else:
        raise ValueError(f"weighting desconocido: {weighting}")

    # puntos válidos: obs y sys finitos y peso > 0
    ok = np.isfinite(av) & np.isfinite(bv) & np.isfinite(wv) & (wv > 0)
    av, bv, wv = av[ok], bv[ok], wv[ok]
    return {
        "congruence": weighted_congruence(av, bv, wv),
        "pattern_corr": weighted_pattern_corr(av, bv, wv),
        "n_points": int(ok.sum()),
    }
