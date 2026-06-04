"""Numerical tests for the MCA core (``medsahel.core.mca``).

Covers the deliberate divergences from ``MCA.m``: the corrected SCF definition (D-1) and
the deterministic sign convention (D-5), plus recovery of a known coupled mode.
"""

import numpy as np
import pytest

from medsahel.core.mca import mca


def _coupled_fields(seed=0, nt=40, ny=12, nz=9, strength=3.0):
    """Two anomaly fields sharing one dominant coupled mode, shaped (space, time)."""
    rng = np.random.default_rng(seed)
    t = rng.standard_normal(nt)              # shared latent time series
    py = rng.standard_normal(ny)             # spatial loading of y
    pz = rng.standard_normal(nz)             # spatial loading of z
    y = strength * np.outer(py, t) + 0.3 * rng.standard_normal((ny, nt))
    z = strength * np.outer(pz, t) + 0.3 * rng.standard_normal((nz, nt))
    return y, z, t


def test_scf_is_squared_singular_fraction():
    """D-1: scf must be s**2 / sum(s**2), not s / sum(s)."""
    y, z, _ = _coupled_fields()
    res = mca(y, z, mode=1)

    c = (y @ z.T) / (y.shape[1] - 1)
    s = np.linalg.svd(c, compute_uv=False)
    expected = s[0] ** 2 / np.sum(s**2)

    assert res.scf == pytest.approx(expected)
    # and NOT the mislabelled MATLAB quantity s/sum(s)
    wrong = s[0] / np.sum(s)
    assert abs(res.scf - wrong) > 1e-6
    assert res.scf_all.sum() == pytest.approx(1.0)


def test_expansion_coefficients_are_standardised():
    y, z, _ = _coupled_fields()
    res = mca(y, z, mode=1)
    assert res.u.std(ddof=1) == pytest.approx(1.0)
    assert res.v.std(ddof=1) == pytest.approx(1.0)
    assert res.u.shape == (y.shape[1],)


def test_dominant_mode_recovers_latent_series():
    """The leading expansion coefficients should track the shared latent series."""
    y, z, t = _coupled_fields(strength=5.0)
    res = mca(y, z, mode=1)
    assert res.scf > 0.8  # one strongly dominant coupled mode
    assert abs(np.corrcoef(res.u, t)[0, 1]) > 0.95
    assert abs(np.corrcoef(res.v, t)[0, 1]) > 0.95
    # u and v co-vary (that is the point of MCA)
    assert abs(np.corrcoef(res.u, res.v)[0, 1]) > 0.9


def test_sign_convention_is_deterministic():
    """D-5: default sign is reproducible (largest |left loading| positive)."""
    y, z, _ = _coupled_fields()
    res = mca(y, z, mode=1)
    idx = int(np.argmax(np.abs(res.left_pattern)))
    assert res.left_pattern[idx] > 0
    # calling again gives the identical result (no manual/random sign step)
    res2 = mca(y, z, mode=1)
    np.testing.assert_array_equal(res.u, res2.u)


def test_sign_reference_aligns_u():
    y, z, t = _coupled_fields()
    res_pos = mca(y, z, mode=1, sign_reference=t)
    res_neg = mca(y, z, mode=1, sign_reference=-t)
    assert np.corrcoef(res_pos.u, t)[0, 1] > 0
    assert np.corrcoef(res_neg.u, t)[0, 1] < 0
    np.testing.assert_allclose(res_pos.u, -res_neg.u)


def test_invalid_inputs_raise():
    y, z, _ = _coupled_fields()
    with pytest.raises(ValueError):
        mca(y, z[:, :5])  # mismatched time axis
    with pytest.raises(ValueError):
        mca(y, z, mode=999)  # mode out of range
