"""Low-pass Butterworth filtering for interannual analysis.

Port of ``lowButter.m`` (D-7). The original is sound -- 4th-order Butterworth,
zero-phase ``filtfilt``, with Mann (2004) "minimum slope" reflection padding at the
boundaries -- so this is a faithful 1:1 port, parameterised via ``config.yaml``.

The *interannual* (high-pass) signal used throughout the study is
``total - lowpass`` (see :func:`interannual`).

Sampling is assumed to be **one value per year** (JAS seasonal means), so the Nyquist
period is 2 years and the normalised cutoff is ``Wn = 2 / cutoff_years`` -- identical to
the MATLAB ``butter(4, 2/cutoffper, 'low')`` call.
"""

from __future__ import annotations

import numpy as np
from scipy.signal import butter, filtfilt


def _mann2004_pad(series: np.ndarray) -> tuple[np.ndarray, int]:
    """Reflection padding à la Mann (2004), reproducing ``lowButter.m`` exactly.

    For a length-``n`` series the original builds ``[flip(x)[:-1]; x; flip(x)[1:]]``
    (length ``3n-2``), filters it, and keeps the central ``n`` samples. This even
    reflection about each endpoint minimises the artificial slope the filter sees at the
    boundaries.
    """
    n = series.shape[0]
    rev = series[::-1]
    padded = np.concatenate([rev[:-1], series, rev[1:]])  # length 3n-2
    return padded, n


def lowpass_butter(anom: np.ndarray, cutoff_years: float, order: int = 4) -> np.ndarray:
    """Zero-phase low-pass Butterworth filter, applied column-wise.

    Parameters
    ----------
    anom
        Anomaly array. Either 1-D ``(time,)`` or 2-D ``(time, space)``; the filter is
        applied independently to every column (à la ``lowButter.m``).
    cutoff_years
        Cutoff period in years. Periods longer than this pass; shorter ones are removed.
    order
        Butterworth order (MATLAB used 4).

    Returns
    -------
    np.ndarray
        Low-frequency component, same shape as ``anom``.

    Notes
    -----
    MATLAB reference: ``lowButter.m`` (D-7). ``Wn = 2 / cutoff_years`` matches the MATLAB
    normalisation (1 = Nyquist = 0.5 cycles/year for annual sampling). ``filtfilt`` is
    called with odd-reflection internal padding (``padlen = 3*(max(len(a),len(b))-1)``) to
    mirror MATLAB's ``filtfilt`` defaults; the outer Mann-2004 reflection is applied first.
    """
    anom = np.asarray(anom, dtype=float)
    wn = 2.0 / float(cutoff_years)
    if not 0.0 < wn < 1.0:
        raise ValueError(
            f"normalised cutoff Wn = 2/cutoff_years = {wn:.4g} must be in (0, 1); "
            f"cutoff_years={cutoff_years} is too short/long for annual sampling"
        )
    b, a = butter(order, wn, btype="low")
    padlen = 3 * (max(len(a), len(b)) - 1)

    squeeze = anom.ndim == 1
    work = anom[:, None] if squeeze else anom
    if work.ndim != 2:
        raise ValueError(f"anom must be 1-D or 2-D; got shape {anom.shape}")

    out = np.empty_like(work)
    for j in range(work.shape[1]):
        col = work[:, j]
        if np.isnan(col).any():
            out[:, j] = np.nan
            continue
        padded, n = _mann2004_pad(col)
        filtered = filtfilt(b, a, padded, padtype="odd", padlen=padlen)
        out[:, j] = filtered[n - 1 : 2 * n - 1]  # central n samples

    return out[:, 0] if squeeze else out


def interannual(anom: np.ndarray, cutoff_years: float, order: int = 4) -> np.ndarray:
    """Interannual (high-pass) component: ``anom - lowpass_butter(anom, ...)``."""
    return anom - lowpass_butter(anom, cutoff_years, order=order)
