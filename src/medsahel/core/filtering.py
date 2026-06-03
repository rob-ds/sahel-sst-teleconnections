"""Low-pass Butterworth filtering for interannual analysis.

Port of ``lowButter.m`` (D-7). The original is sound (4th-order Butterworth,
zero-phase ``filtfilt``, reflection padding à la Mann 2004); this is a faithful
port parameterised via ``config.yaml``. The *interannual* signal is
``total - lowpass``.

STUB: implement alongside the rest of core (low risk, D-7).
"""

from __future__ import annotations

import numpy as np


def lowpass_butter(anom: np.ndarray, cutoff_years: float, order: int = 4) -> np.ndarray:
    """Zero-phase low-pass filter applied column-wise to ``anom`` (time, space).

    MATLAB reference: ``lowButter.m``. See D-7.
    """
    raise NotImplementedError("Implement with scipy.signal.butter/filtfilt (D-7).")


def interannual(anom: np.ndarray, cutoff_years: float, order: int = 4) -> np.ndarray:
    """Interannual (high-pass) component = ``anom - lowpass_butter(anom, ...)``."""
    raise NotImplementedError("Implement after lowpass_butter (D-7).")
