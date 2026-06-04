"""Tests for Ebisuzaki phase-randomised surrogates (``sahelsst.core.surrogates``)."""

import numpy as np

from sahelsst.core.surrogates import phase_randomize


def test_surrogates_preserve_power_spectrum():
    rng = np.random.default_rng(0)
    x = np.cumsum(rng.standard_normal(64))  # red-noise-ish series
    surr = phase_randomize(x, 50, rng=rng)
    assert surr.shape == (50, x.size)
    amp_x = np.abs(np.fft.rfft(x - x.mean()))
    for s in surr[:10]:
        amp_s = np.abs(np.fft.rfft(s - s.mean()))
        np.testing.assert_allclose(amp_s, amp_x, atol=1e-8)


def test_surrogates_are_real_and_phase_randomised():
    rng = np.random.default_rng(1)
    x = np.sin(np.linspace(0, 6 * np.pi, 80))
    surr = phase_randomize(x, 5, rng=rng)
    assert np.isrealobj(surr)
    # surrogates differ from the original (phases changed)
    assert not np.allclose(surr[0], x - x.mean(), atol=1e-6)


def test_surrogates_reproducible_with_seed():
    x = np.random.default_rng(2).standard_normal(50)
    a = phase_randomize(x, 10, rng=np.random.default_rng(7))
    b = phase_randomize(x, 10, rng=np.random.default_rng(7))
    np.testing.assert_array_equal(a, b)


def test_coupled_preserves_spatial_correlation_independent_destroys_it():
    rng = np.random.default_rng(3)
    nt = 200
    base = rng.standard_normal(nt)
    # two columns with strong mutual correlation
    field = np.column_stack([base + 0.1 * rng.standard_normal(nt),
                             base + 0.1 * rng.standard_normal(nt)])
    rho = np.corrcoef(field[:, 0], field[:, 1])[0, 1]

    coupled = phase_randomize(field, 40, rng=np.random.default_rng(4), coupled=True)
    indep = phase_randomize(field, 40, rng=np.random.default_rng(4), coupled=False)

    rc = np.mean([np.corrcoef(s[:, 0], s[:, 1])[0, 1] for s in coupled])
    ri = np.mean([np.corrcoef(s[:, 0], s[:, 1])[0, 1] for s in indep])

    assert abs(rc - rho) < 0.05      # coupled keeps the spatial covariance
    assert abs(ri) < 0.2             # independent scrambles it toward zero
