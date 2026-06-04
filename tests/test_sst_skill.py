"""Tests for the D-10 SST-skill model-selection module (``sahelsst.analysis.sst_skill``)."""

import numpy as np
import pytest

from sahelsst.analysis.sst_skill import (
    acc_field_significance,
    acc_map,
    effective_n_corr,
    msss,
    regional_skill,
    select_systems,
)


# --------------------------------------------------------------------------- #
# helpers: spatially-autocorrelated synthetic fields
# --------------------------------------------------------------------------- #
def _patterns(rng, nx, n_modes):
    g = np.linspace(0, np.pi, nx)
    return np.array([np.sin((k + 1) * g) for k in range(n_modes)])  # (n_modes, nx)


def _obs_field(rng, nt=40, nx=60, n_modes=3):
    pats = _patterns(rng, nx, n_modes)
    tcoef = rng.standard_normal((nt, n_modes))
    return tcoef @ pats + 0.2 * rng.standard_normal((nt, nx))


def _skillful(rng, obs, noise=0.3):
    return obs + noise * rng.standard_normal(obs.shape)


# --------------------------------------------------------------------------- #
# ACC and effective DOF
# --------------------------------------------------------------------------- #
def test_acc_map_matches_numpy():
    rng = np.random.default_rng(0)
    h = rng.standard_normal((30, 5))
    o = rng.standard_normal((30, 5))
    expected = np.array([np.corrcoef(h[:, j], o[:, j])[0, 1] for j in range(5)])
    np.testing.assert_allclose(acc_map(h, o), expected)


def test_effective_n_smaller_for_red_noise():
    rng = np.random.default_rng(1)
    n = 200
    red = np.zeros((n, 1))
    for i in range(1, n):
        red[i] = 0.8 * red[i - 1] + rng.standard_normal()
    white = rng.standard_normal((n, 1))
    n_eff_red = effective_n_corr(red, red)[0]
    n_eff_white = effective_n_corr(white, white)[0]
    assert n_eff_red < 0.5 * n
    assert n_eff_white > 0.6 * n


# --------------------------------------------------------------------------- #
# MSSS / Murphy decomposition
# --------------------------------------------------------------------------- #
def test_msss_decomposition_identity():
    rng = np.random.default_rng(2)
    o = rng.standard_normal((50, 4))
    h = 0.7 * o + 0.5 * rng.standard_normal((50, 4)) + 0.1
    d = msss(h, o)
    # 1 - MSE/var_o, with var_o about the obs mean (Murphy reference = climatology)
    mse = ((h - o) ** 2).mean(axis=0)
    var_o = o.var(axis=0)
    np.testing.assert_allclose(d.msss, 1 - mse / var_o, atol=1e-10)
    # and the component form matches
    np.testing.assert_allclose(
        d.msss, d.correlation**2 - d.conditional_bias - d.unconditional_bias, atol=1e-10
    )


def test_msss_perfect_and_climatology():
    rng = np.random.default_rng(3)
    o = rng.standard_normal((40, 3))
    o = o - o.mean(axis=0)                              # anomalies (climatology = 0)
    assert np.allclose(msss(o, o).msss, 1.0)            # perfect forecast
    clim = np.zeros_like(o)
    np.testing.assert_allclose(msss(clim, o).msss, 0.0, atol=1e-12)  # ties climatology


def test_msss_negative_for_overamplified_but_correlated():
    """High ACC but large amplitude error -> MSSS < 0 (the case ACC alone would miss)."""
    rng = np.random.default_rng(4)
    o = rng.standard_normal((60, 1))
    h = 3.0 * o + 0.05 * rng.standard_normal((60, 1))  # r~1 but sigma_ratio~3
    d = msss(h, o)
    assert d.correlation[0] > 0.95
    assert d.msss[0] < 0.0


# --------------------------------------------------------------------------- #
# Field significance (the Cochran replacement)
# --------------------------------------------------------------------------- #
def test_field_significance_passes_for_skillful_field():
    rng = np.random.default_rng(5)
    obs = _obs_field(rng)
    hind = _skillful(rng, obs, noise=0.3)
    fs = acc_field_significance(hind, obs, n_surrogates=200, seed=10)
    assert fs.passes
    assert fs.field_pvalue < 0.05
    assert fs.significant_fraction > 0.5
    # FDR mask is never more liberal than the raw pointwise mask
    assert fs.significant_mask_fdr.sum() <= fs.significant_mask.sum()


def test_field_significance_controls_false_positives_under_no_skill():
    """No-skill but spatially-autocorrelated hindcasts: the field test must NOT pass often,
    even though a naive significant-gridpoint count (Cochran-style) would over-reject."""
    passes = 0
    naive_would_flag = 0
    n_trials = 8
    for t in range(n_trials):
        rng = np.random.default_rng(100 + t)
        obs = _obs_field(rng)
        hind = _obs_field(rng)  # independent of obs, same spatial autocorrelation
        fs = acc_field_significance(hind, obs, n_surrogates=200, seed=200 + t)
        passes += fs.passes
        # a naive criterion "any locally-significant points present" fires often by chance
        naive_would_flag += fs.n_significant > 0
    assert passes <= 2                  # field test keeps false positives ~ at/below alpha
    assert naive_would_flag >= n_trials // 2  # naive count is fooled by spatial structure


# --------------------------------------------------------------------------- #
# System selection driver (option C, with the switch to option B)
# --------------------------------------------------------------------------- #
def _region_data(rng, mode="skill", noise=0.3, amp=1.0):
    obs = _obs_field(rng)
    if mode == "skill":
        hind = amp * _skillful(rng, obs, noise=noise)
    elif mode == "anti":
        hind = -obs + noise * rng.standard_normal(obs.shape)  # anticorrelated -> fails for sure
    else:
        raise ValueError(mode)
    return {"hindcast": hind, "obs": obs}


def test_select_systems_acc_gate_only():
    rng = np.random.default_rng(20)
    data = {
        "GOOD": {1: {r: _region_data(rng, "skill") for r in ("ETPAC", "ETATL", "MED")}},
        "PARTIAL": {1: {
            "ETPAC": _region_data(rng, "skill"),
            "ETATL": _region_data(rng, "skill"),
            "MED": _region_data(rng, "anti"),  # fails one region (no positive ACC)
        }},
    }
    res = {s.system: s for s in select_systems(data, n_surrogates=200, seed=30)}
    assert res["GOOD"].selected
    assert not res["PARTIAL"].selected
    assert "MED[ACC✗]" in res["PARTIAL"].reason()


def test_msss_gate_can_reject_acc_passing_system():
    """A system ACC-skillful everywhere but grossly over-amplified in one region passes the
    ACC gate (option C) yet is rejected once the MSSS hard gate is on (option B)."""
    rng = np.random.default_rng(40)
    data = {
        "OVERAMP": {1: {
            "ETPAC": _region_data(rng, "skill"),
            "ETATL": _region_data(rng, "skill"),
            "MED": _region_data(rng, "skill", amp=3.0),  # r high, MSSS < 0
        }},
    }
    acc_only = select_systems(data, n_surrogates=200, seed=50)[0]
    with_gate = select_systems(
        data, n_surrogates=200, seed=50, msss_gate=True, msss_threshold=0.0
    )[0]
    assert acc_only.selected            # option C: ACC gate alone -> selected
    assert not with_gate.selected       # option B: MSSS gate -> rejected
    assert with_gate.regions["MED"].index_msss_value < 0.0


def test_select_systems_requires_known_regions():
    rng = np.random.default_rng(60)
    data = {"S": {1: {"ETPAC": _region_data(rng, "skill")}}}
    with pytest.raises(KeyError):
        select_systems(data, regions=("ETPAC", "MED"), n_surrogates=50, seed=1)
