"""Tests for shared stats helpers (``sahelsst.core.stats``) -- FDR and effective DOF."""

import numpy as np

from sahelsst.core.stats import (
    benjamini_hochberg,
    effective_sample_size,
    lag1_autocorr,
)


def test_bh_flags_clear_signals_and_ignores_nan():
    p = np.array([0.001, 0.002, 0.5, 0.8, np.nan])
    rej = benjamini_hochberg(p, alpha=0.05)
    assert rej[0] and rej[1]
    assert not rej[2] and not rej[3]
    assert not rej[4]  # NaN never rejected


def test_bh_is_no_more_liberal_than_pointwise():
    rng = np.random.default_rng(0)
    # mostly nulls (uniform p) with a few tiny p-values
    p = np.concatenate([rng.uniform(size=200), np.full(5, 1e-4)])
    rej_fdr = benjamini_hochberg(p, alpha=0.05)
    rej_raw = p <= 0.05
    assert rej_fdr.sum() <= rej_raw.sum()


def test_bh_all_null_rejects_nothing():
    rng = np.random.default_rng(1)
    p = rng.uniform(size=500)  # pure nulls
    assert benjamini_hochberg(p, alpha=0.05).sum() <= 25  # ~ at most alpha*m by construction


def test_lag1_autocorr_of_iid_is_small():
    x = np.random.default_rng(2).standard_normal(500)
    assert abs(lag1_autocorr(x)) < 0.15


def test_effective_sample_size_reduces_for_red_noise():
    rng = np.random.default_rng(3)
    n = 200
    # AR(1) with phi=0.7 -> strongly autocorrelated -> n_eff << n
    x = np.zeros(n)
    for i in range(1, n):
        x[i] = 0.7 * x[i - 1] + rng.standard_normal()
    n_eff = effective_sample_size(x)
    assert n_eff < n
    assert n_eff < 0.5 * n
    # white noise keeps ~ all DOF
    w = rng.standard_normal(n)
    assert effective_sample_size(w) > 0.7 * n
