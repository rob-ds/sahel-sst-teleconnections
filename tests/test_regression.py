"""Numerical tests for regression maps and their significance (``sahelsst.core.regression``).

Covers the corrected significance testing (D-2), the Monte Carlo difference test (D-3),
reproducibility/seeding (D-4) and the optional FDR control (D-6).
"""

import numpy as np
import pytest

from sahelsst.core.regression import (
    montecarlo_significance,
    regression_diff,
    regression_map,
)


def _field_from_index(u, betas, noise=0.5, seed=0):
    """Build field (time, space) = beta_j * u + noise, per column."""
    rng = np.random.default_rng(seed)
    nt = u.shape[0]
    betas = np.asarray(betas, float)
    signal = np.outer(u, betas)  # (time, space)
    return signal + noise * rng.standard_normal((nt, betas.size))


def test_slope_recovers_known_coefficients():
    rng = np.random.default_rng(1)
    u = rng.standard_normal(60)
    u = (u - u.mean()) / u.std(ddof=1)
    betas = np.array([2.0, -1.5, 0.0, 0.7])
    field = _field_from_index(u, betas, noise=0.2, seed=2)
    res = regression_map(u, field, method="ttest")
    np.testing.assert_allclose(res.slope, betas, atol=0.15)


def test_significance_separates_signal_from_noise():
    rng = np.random.default_rng(3)
    u = rng.standard_normal(80)
    # two strong columns, two pure-noise columns
    betas = np.array([3.0, 0.0, -3.0, 0.0])
    field = _field_from_index(u, betas, noise=1.0, seed=4)
    res = regression_map(u, field, method="montecarlo", n_permutations=2000, seed=42)
    # strong columns significant, noise columns not
    assert res.pvalue[0] < 0.05 and res.pvalue[2] < 0.05
    assert res.pvalue[1] > 0.05 and res.pvalue[3] > 0.05
    assert np.isfinite(res.significant[0]) and np.isnan(res.significant[1])


def test_montecarlo_is_reproducible_with_seed():
    rng = np.random.default_rng(5)
    u = rng.standard_normal(50)
    field = _field_from_index(u, [1.0, 0.0, 2.0], noise=1.0, seed=6)
    p1 = montecarlo_significance(u, field, n_permutations=500, seed=123)
    p2 = montecarlo_significance(u, field, n_permutations=500, seed=123)
    p3 = montecarlo_significance(u, field, n_permutations=500, seed=999)
    np.testing.assert_array_equal(p1, p2)  # D-4: seeded -> reproducible
    assert not np.array_equal(p1, p3)


def test_ttest_and_montecarlo_broadly_agree():
    rng = np.random.default_rng(7)
    u = rng.standard_normal(70)
    betas = np.array([2.5, 0.0, 1.2, 0.0, -2.0])
    field = _field_from_index(u, betas, noise=1.0, seed=8)
    rt = regression_map(u, field, method="ttest")
    rm = regression_map(u, field, method="montecarlo", n_permutations=2000, seed=1)
    # same slope, and significance decisions agree at alpha=0.05
    np.testing.assert_allclose(rt.slope, rm.slope)
    np.testing.assert_array_equal(rt.pvalue < 0.05, rm.pvalue < 0.05)


def test_fdr_is_more_conservative():
    """D-6: FDR control should never flag more points than the raw threshold."""
    rng = np.random.default_rng(9)
    u = rng.standard_normal(60)
    betas = np.concatenate([np.full(5, 2.0), np.zeros(50)])  # few real, many null
    field = _field_from_index(u, betas, noise=1.0, seed=10)
    raw = regression_map(u, field, method="ttest", fdr=False)
    fdr = regression_map(u, field, method="ttest", fdr=True)
    assert np.isfinite(fdr.significant).sum() <= np.isfinite(raw.significant).sum()


def test_regression_diff_detects_difference():
    rng = np.random.default_rng(11)
    nt = 80
    u1 = rng.standard_normal(nt)
    u2 = rng.standard_normal(nt)
    # column 0: different slope between the two; column 1: same slope
    f1 = np.column_stack([3.0 * u1, 1.0 * u1]) + 0.5 * rng.standard_normal((nt, 2))
    f2 = np.column_stack([0.0 * u2, 1.0 * u2]) + 0.5 * rng.standard_normal((nt, 2))
    res = regression_diff(u1, f1, u2, f2, n_permutations=2000, seed=3)
    assert res.pvalue[0] < 0.05  # genuinely different
    assert res.pvalue[1] > 0.05  # same relationship
    with pytest.raises(ValueError):
        regression_diff(u1, f1, u2, f2[:, :1])  # mismatched grids
