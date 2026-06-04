"""Regression maps onto MCA expansion coefficients, with significance.

Ports of ``RGttest.m``, ``RGvarsig.m``, ``difRGttest1/2.m``, ``RgMontecarlo(2).m`` and
``difRgMontecarlo.m``, with the deliberate, documented divergences from the audit:

* **D-2** -- significance of a regression map is tested properly (a permutation test on
  the regression slope, or a t-test on the correlation), *not* the original paired
  ``ttest(U, x_i)``, which compared the means of two series rather than the relationship.
* **D-3** -- significance of a *difference* of regressions uses a permutation test
  (``difRgMontecarlo`` -> ``RgMontecarlo``), not ``ttest2`` on the products ``U.*x``.
* **D-4** -- Monte Carlo is vectorised, seeded (reproducible), with ``n_permutations``
  configurable (default 1000, vs the original unseeded 300).
* **D-6** -- a single significance method for the whole study, with optional
  field/FDR control (Wilks 2016) via :func:`medsahel.core.stats.benjamini_hochberg`.

Convention: ``u`` is a (standardised) MCA expansion coefficient ``(time,)`` and ``field``
is ``(time, space)``. The regression *slope* is the least-squares coefficient of ``field``
on ``u`` (``cov(u, x) / var(u)``); when ``u`` is unit-variance this is the change in the
field per one standard deviation of ``u`` -- the standard "regression onto the expansion
coefficient" map. Drop NaN columns first (see :mod:`medsahel.core.masking`).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import stats as _spstats

from .stats import benjamini_hochberg


@dataclass
class RegressionMap:
    """Regression map and its significance.

    Attributes
    ----------
    slope
        Regression coefficient at every grid column, shape ``(space,)``.
    pvalue
        Two-tailed p-value at every column.
    significant
        ``slope`` where the null is rejected, NaN elsewhere (mirrors ``Rg_sig`` in MATLAB).
    method
        ``"montecarlo"`` or ``"ttest"``.
    level
        Confidence level used (percent).
    fdr
        Whether Benjamini--Hochberg FDR control was applied to build ``significant``.
    """

    slope: np.ndarray
    pvalue: np.ndarray
    significant: np.ndarray
    method: str
    level: float
    fdr: bool


def _as_index(u: np.ndarray) -> np.ndarray:
    u = np.asarray(u, dtype=float).ravel()
    return u - u.mean()


def _slopes(u_centered: np.ndarray, field_centered: np.ndarray) -> np.ndarray:
    """Least-squares slopes of every column of ``field`` on ``u`` (both pre-centered)."""
    denom = float(u_centered @ u_centered)
    return (u_centered @ field_centered) / denom


def montecarlo_significance(
    u: np.ndarray,
    field: np.ndarray,
    *,
    n_permutations: int = 1000,
    seed: int | None = None,
) -> np.ndarray:
    """Two-tailed permutation p-values for a regression map (port of ``RgMontecarlo2.m``).

    The null is built by shuffling the time ordering of ``u`` and recomputing the slope at
    every column; the p-value is the fraction of permutations whose ``|slope|`` reaches or
    exceeds the observed ``|slope|``. Vectorised over permutations and seeded (D-4).
    """
    u_c = _as_index(u)
    field = np.asarray(field, dtype=float)
    fld_c = field - field.mean(axis=0, keepdims=True)
    obs = np.abs(_slopes(u_c, fld_c))

    rng = np.random.default_rng(seed)
    nt = u_c.shape[0]
    denom = float(u_c @ u_c)

    count = np.zeros(field.shape[1], dtype=float)
    for _ in range(n_permutations):
        u_perm = u_c[rng.permutation(nt)]
        perm_slope = np.abs((u_perm @ fld_c) / denom)
        count += perm_slope >= obs
    return count / n_permutations


def regression_map(
    u: np.ndarray,
    field: np.ndarray,
    *,
    method: str = "montecarlo",
    level: float = 95.0,
    n_permutations: int = 1000,
    seed: int | None = None,
    fdr: bool = False,
) -> RegressionMap:
    """Regression of ``field`` (time, space) onto index ``u`` (time,), with significance.

    Parameters
    ----------
    u
        Expansion coefficient / index, shape ``(time,)``.
    field
        Anomaly field, shape ``(time, space)`` (NaN columns dropped beforehand).
    method
        ``"montecarlo"`` (permutation, D-2/D-4, default) or ``"ttest"`` (t-test on the
        Pearson correlation, ``t = r*sqrt((n-2)/(1-r**2))``, ``df = n-2``).
    level
        Confidence level in percent (e.g. 95).
    n_permutations, seed
        Monte Carlo settings (D-4).
    fdr
        If True, build ``significant`` with Benjamini--Hochberg FDR control at
        ``alpha = 1 - level/100`` instead of the raw pointwise threshold (D-6).

    Returns
    -------
    RegressionMap

    Notes
    -----
    MATLAB reference: ``RGttest.m`` / ``RGvarsig.m`` (D-2, D-4, D-6).
    """
    u_c = _as_index(u)
    field = np.asarray(field, dtype=float)
    fld_c = field - field.mean(axis=0, keepdims=True)
    slope = _slopes(u_c, fld_c)
    alpha = 1.0 - level / 100.0

    if method == "montecarlo":
        pvalue = montecarlo_significance(
            u, field, n_permutations=n_permutations, seed=seed
        )
    elif method == "ttest":
        n = u_c.shape[0]
        su = np.sqrt(u_c @ u_c)
        sf = np.sqrt(np.sum(fld_c**2, axis=0))
        with np.errstate(divide="ignore", invalid="ignore"):
            r = (u_c @ fld_c) / (su * sf)
            r = np.clip(r, -1.0, 1.0)
            t = r * np.sqrt((n - 2) / (1.0 - r**2))
            pvalue = 2.0 * _spstats.t.sf(np.abs(t), df=n - 2)
        pvalue = np.where(sf == 0, np.nan, pvalue)
    else:
        raise ValueError(f"method must be 'montecarlo' or 'ttest'; got {method!r}")

    if fdr:
        sig_mask = benjamini_hochberg(pvalue, alpha=alpha)
    else:
        sig_mask = pvalue <= alpha

    significant = np.where(sig_mask, slope, np.nan)
    return RegressionMap(
        slope=slope,
        pvalue=pvalue,
        significant=significant,
        method=method,
        level=level,
        fdr=fdr,
    )


def regression_diff(
    u1: np.ndarray,
    field1: np.ndarray,
    u2: np.ndarray,
    field2: np.ndarray,
    *,
    level: float = 95.0,
    n_permutations: int = 1000,
    seed: int | None = None,
    fdr: bool = False,
) -> RegressionMap:
    """Significance of the difference between two regression maps (port of ``RgMontecarlo.m``).

    Computes ``slope1 - slope2`` on a common grid and tests it with a permutation test:
    each field's index is shuffled independently, the difference of slopes is recomputed,
    and the p-value is the fraction of permutations with ``|diff|`` >= the observed
    ``|diff|`` (two-tailed, seeded, vectorised). Replaces the ``ttest2``-of-products proxy
    in ``difRGttest1/2.m`` (D-3).

    Notes
    -----
    MATLAB reference: ``difRgMontecarlo.m`` -> ``RgMontecarlo.m`` (D-3, D-4).
    """
    field1 = np.asarray(field1, dtype=float)
    field2 = np.asarray(field2, dtype=float)
    if field1.shape[1] != field2.shape[1]:
        raise ValueError(
            f"field1 and field2 must share the space axis; "
            f"got {field1.shape[1]} vs {field2.shape[1]} columns"
        )
    u1_c = _as_index(u1)
    u2_c = _as_index(u2)
    f1_c = field1 - field1.mean(axis=0, keepdims=True)
    f2_c = field2 - field2.mean(axis=0, keepdims=True)

    slope = _slopes(u1_c, f1_c) - _slopes(u2_c, f2_c)
    obs = np.abs(slope)
    alpha = 1.0 - level / 100.0

    rng = np.random.default_rng(seed)
    d1 = float(u1_c @ u1_c)
    d2 = float(u2_c @ u2_c)
    n1 = u1_c.shape[0]
    n2 = u2_c.shape[0]

    count = np.zeros(field1.shape[1], dtype=float)
    for _ in range(n_permutations):
        s1 = (u1_c[rng.permutation(n1)] @ f1_c) / d1
        s2 = (u2_c[rng.permutation(n2)] @ f2_c) / d2
        count += np.abs(s1 - s2) >= obs
    pvalue = count / n_permutations

    if fdr:
        sig_mask = benjamini_hochberg(pvalue, alpha=alpha)
    else:
        sig_mask = pvalue <= alpha

    significant = np.where(sig_mask, slope, np.nan)
    return RegressionMap(
        slope=slope,
        pvalue=pvalue,
        significant=significant,
        method="montecarlo",
        level=level,
        fdr=fdr,
    )
