"""Tests for the Butterworth interannual filter (``medsahel.core.filtering``) -- D-7."""

import numpy as np
import pytest

from medsahel.core.filtering import interannual, lowpass_butter
from medsahel.core.masking import drop_nan_columns, restore_nan_columns


def test_lowpass_preserves_shape_and_length():
    x = np.random.default_rng(0).standard_normal(48)
    y = lowpass_butter(x, cutoff_years=8.0)
    assert y.shape == x.shape

    field = np.random.default_rng(1).standard_normal((48, 5))
    yf = lowpass_butter(field, cutoff_years=8.0)
    assert yf.shape == field.shape


def test_lowpass_removes_high_frequency_keeps_low():
    n = 120
    t = np.arange(n)
    slow = np.sin(2 * np.pi * t / 30.0)      # 30-yr cycle -> passes an 8-yr low-pass
    fast = np.sin(2 * np.pi * t / 3.0)       # 3-yr cycle -> removed
    x = slow + fast
    low = lowpass_butter(x, cutoff_years=8.0)
    # low-pass keeps the slow component (drop edges to avoid boundary transients)
    inner = slice(10, n - 10)
    assert np.corrcoef(low[inner], slow[inner])[0, 1] > 0.99
    # interannual = total - low recovers the fast component
    hi = interannual(x, cutoff_years=8.0)
    assert np.corrcoef(hi[inner], fast[inner])[0, 1] > 0.99


def test_decomposition_sums_back_to_total():
    x = np.random.default_rng(2).standard_normal(60)
    low = lowpass_butter(x, cutoff_years=8.0)
    hi = interannual(x, cutoff_years=8.0)
    np.testing.assert_allclose(low + hi, x, atol=1e-10)


def test_zero_phase_symmetry():
    """filtfilt is zero-phase: a symmetric input yields a symmetric output."""
    n = 81
    t = np.arange(n) - n // 2
    x = np.exp(-(t**2) / (2 * 8.0**2))  # symmetric Gaussian bump
    low = lowpass_butter(x, cutoff_years=8.0)
    np.testing.assert_allclose(low, low[::-1], atol=1e-8)


def test_nan_column_propagates():
    field = np.random.default_rng(3).standard_normal((40, 3))
    field[:, 1] = np.nan
    low = lowpass_butter(field, cutoff_years=8.0)
    assert np.isnan(low[:, 1]).all()
    assert np.isfinite(low[:, 0]).all()


def test_invalid_cutoff_raises():
    x = np.zeros(40)
    with pytest.raises(ValueError):
        lowpass_butter(x, cutoff_years=1.5)  # Wn >= 1 (cutoff shorter than Nyquist)


def test_masking_roundtrip():
    rng = np.random.default_rng(4)
    field = rng.standard_normal((30, 8))
    field[:, [2, 5]] = np.nan
    valid, mask = drop_nan_columns(field)
    assert valid.shape == (30, 6)
    assert mask.tolist() == [True, True, False, True, True, False, True, True]
    # reinsert a per-column statistic onto the full grid
    full = restore_nan_columns(valid.mean(axis=0), mask)
    assert np.isnan(full[[2, 5]]).all()
    np.testing.assert_allclose(full[mask], valid.mean(axis=0))
