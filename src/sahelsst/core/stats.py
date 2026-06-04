"""Shared statistical helpers: FDR control and effective sample size.

These underpin the modern significance machinery requested in the audit:
  * D-6  -- optional field/FDR significance for regression maps.
  * D-10 -- effective degrees of freedom and field significance for model selection.

They are deliberately small and dependency-light so they can be reused by both the
regression maps and the SST-skill model-selection module.
"""

from __future__ import annotations

import numpy as np


def benjamini_hochberg(pvalues: np.ndarray, alpha: float = 0.05) -> np.ndarray:
    """Benjamini--Hochberg false-discovery-rate control (Wilks 2016 for climate maps).

    Parameters
    ----------
    pvalues
        Array of p-values (any shape). NaNs are treated as "not tested" and never
        flagged significant.
    alpha
        Target false-discovery rate (control level).

    Returns
    -------
    np.ndarray
        Boolean array, same shape as ``pvalues``, ``True`` where the local null is
        rejected under global FDR control.

    Notes
    -----
    Wilks (2016, *BAMS*) recommends FDR control over naive pointwise testing for maps,
    because counting raw significant gridpoints ignores spatial multiplicity. The global
    test rejects the field null if **any** point survives, and the surviving points are
    those with ``p <= p_threshold`` where ``p_threshold`` is the largest BH cutoff.
    """
    p = np.asarray(pvalues, dtype=float)
    flat = p.ravel()
    finite = np.isfinite(flat)
    out = np.zeros_like(flat, dtype=bool)

    pv = flat[finite]
    m = pv.size
    if m == 0:
        return out.reshape(p.shape)

    order = np.argsort(pv)
    ranks = np.arange(1, m + 1)
    bh = alpha * ranks / m
    passed = pv[order] <= bh
    if passed.any():
        kmax = np.max(np.nonzero(passed))  # largest rank meeting the BH line
        p_threshold = pv[order][kmax]
        rejected = pv <= p_threshold
        idx_finite = np.nonzero(finite)[0]
        out[idx_finite[rejected]] = True
    return out.reshape(p.shape)


def lag1_autocorr(x: np.ndarray) -> float:
    """Lag-1 autocorrelation of a 1-D series (used for effective sample size)."""
    x = np.asarray(x, dtype=float)
    x = x - x.mean()
    denom = np.sum(x * x)
    if denom == 0:
        return 0.0
    return float(np.sum(x[:-1] * x[1:]) / denom)


def effective_sample_size(x: np.ndarray) -> float:
    """Effective sample size accounting for lag-1 autocorrelation.

    ``n_eff = n * (1 - r1) / (1 + r1)`` (the standard AR(1) reduction). Relevant to D-3/
    D-10: with only ~24 years -- and an 8-year Butterworth low-pass reddening the spectrum
    -- the temporal degrees of freedom are well below the nominal count, so significance
    tests on correlations/ACC must use ``n_eff`` rather than ``n``.
    """
    x = np.asarray(x, dtype=float)
    n = x.shape[0]
    r1 = lag1_autocorr(x)
    if r1 <= -1.0:
        return float(n)
    n_eff = n * (1.0 - r1) / (1.0 + r1)
    return float(np.clip(n_eff, 2.0, n))
