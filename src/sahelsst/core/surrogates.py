"""Phase-randomised surrogate series (Ebisuzaki 1997).

Surrogates that share the power spectrum of the original series but have random
Fourier phases. They provide the null distribution for significance tests that must
respect the autocorrelation (red noise) of geophysical time series, instead of assuming
independent samples. Used by:

* the SST-skill field significance (D-10), and
* (optionally) the regression-map significance, consistent with the manuscript, which
  evaluates time-series significance with the Ebisuzaki method.

Two modes matter:

* **independent** (``coupled=False``) -- each spatial column is randomised with its own
  phases. This is the pointwise null (each grid point tested on its own).
* **coupled** (``coupled=True``) -- every column is rotated by the *same* per-frequency
  random phase, which preserves the cross-spectrum, i.e. the spatial covariance structure
  of the field (Prichard & Theiler 1994). This is the null needed for *field* significance
  (Livezey & Chen 1983): it asks how many grid points look locally significant by chance
  given the field's own spatial autocorrelation.
"""

from __future__ import annotations

import numpy as np


def phase_randomize(
    x: np.ndarray,
    n_surrogates: int,
    *,
    rng: np.random.Generator,
    coupled: bool = False,
) -> np.ndarray:
    """Generate phase-randomised surrogates of ``x`` (Ebisuzaki 1997).

    Parameters
    ----------
    x
        Series shaped ``(time,)`` or a field ``(time, space)``.
    n_surrogates
        Number of surrogates to generate.
    rng
        A ``numpy.random.Generator`` (seed it upstream for reproducibility).
    coupled
        Only meaningful for 2-D input. If True, all columns share the same random phase
        per frequency (preserves spatial covariance); if False, each column is randomised
        independently.

    Returns
    -------
    np.ndarray
        Surrogates shaped ``(n_surrogates, time)`` for 1-D input or
        ``(n_surrogates, time, space)`` for 2-D input. Each surrogate has (numerically)
        the same power spectrum as ``x`` and is real-valued.
    """
    x = np.asarray(x, dtype=float)
    squeeze = x.ndim == 1
    work = x[:, None] if squeeze else x
    if work.ndim != 2:
        raise ValueError(f"x must be 1-D or 2-D; got shape {x.shape}")

    n, space = work.shape
    xf = np.fft.rfft(work - work.mean(axis=0, keepdims=True), axis=0)  # (nf, space)
    nf = xf.shape[0]
    even = n % 2 == 0

    out = np.empty((n_surrogates, n, space), dtype=float)
    for k in range(n_surrogates):
        if coupled:
            phases = rng.uniform(0.0, 2.0 * np.pi, size=(nf, 1))
        else:
            phases = rng.uniform(0.0, 2.0 * np.pi, size=(nf, space))
        phases[0] = 0.0          # DC stays real (mean already removed)
        if even:
            phases[-1] = 0.0     # Nyquist must stay real for a real surrogate
        rot = np.exp(1j * phases)
        out[k] = np.fft.irfft(xf * rot, n=n, axis=0)

    return out[:, :, 0] if squeeze else out
