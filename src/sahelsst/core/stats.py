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


def partial_corr(x, y, z) -> float:
    """Partial Pearson correlation r_xy.z over finite rows; NaN if fewer than 5 rows."""
    x, y, z = (np.asarray(a, float) for a in (x, y, z))
    ok = np.isfinite(x) & np.isfinite(y) & np.isfinite(z)
    x, y, z = x[ok], y[ok], z[ok]
    if len(x) < 5:
        return np.nan
    rxy = np.corrcoef(x, y)[0, 1]; rxz = np.corrcoef(x, z)[0, 1]; ryz = np.corrcoef(y, z)[0, 1]
    den = np.sqrt((1 - rxz ** 2) * (1 - ryz ** 2))
    return float((rxy - rxz * ryz) / den) if den > 0 else np.nan


def cluster_bootstrap_ci(clusters, stat, *, n_boot: int = 1000, seed: int = 0,
                         q=(2.5, 97.5), cluster_key=None) -> tuple:
    """Percentile CI of `stat` under a cluster bootstrap (clusters resampled with replacement).

    clusters    : one label per row (e.g. the system); all rows of a drawn cluster stay together.
    stat        : callable(row_indices) -> float, evaluated on the concatenated rows of each draw.
    cluster_key : optional callable mapping each label to the label actually resampled, so the
                  resampled unit can be coarsened without changing the caller. ``None`` (the
                  default) resamples the labels as given -- i.e. by system, bit-identical to
                  before. ``systems.centre`` resamples by producing centre, which keeps two
                  versions of the same centre together (robustness check: they share code and
                  therefore share biases, so they are not independent draws).

    Mirrors scripts/29_rain_skill_a2.py::cluster_bootstrap (sorted unique labels, one
    default_rng(seed).choice per replicate, groups concatenated in draw order), so the CIs of
    F8/S15 and F10 come from the same machinery.
    """
    labels = np.asarray(clusters)
    if cluster_key is not None:
        labels = np.array([cluster_key(v) for v in labels.tolist()])
    uniq = np.array(sorted(set(labels.tolist())))
    groups = {u: np.flatnonzero(labels == u) for u in uniq}
    rng = np.random.default_rng(seed)
    vals = np.full(n_boot, np.nan)
    for it in range(n_boot):
        pick = rng.choice(uniq, size=len(uniq), replace=True)
        vals[it] = stat(np.concatenate([groups[u] for u in pick]))
    v = vals[np.isfinite(vals)]
    return tuple(float(np.nanpercentile(v, p)) for p in q) if len(v) else (np.nan, np.nan)


def leave_one_cluster_out(clusters, x, y, z, *, n_boot: int = 1000, seed: int = 0,
                          cluster_key=None) -> list:
    """Partial r_xy.z and its cluster-bootstrap CI recomputed with each cluster dropped in turn.

    Returns [(dropped_label, n_rows, n_clusters, r, ci_lo, ci_hi), ...] in sorted label order.
    The CI of each reduced sample uses `cluster_bootstrap_ci` with the same n_boot and seed.
    `cluster_key` coarsens the resampled unit exactly as in `cluster_bootstrap_ci`; ``None``
    (the default) leaves the labels as given.
    """
    labels = np.asarray(clusters)
    if cluster_key is not None:
        labels = np.array([cluster_key(v) for v in labels.tolist()])
    x, y, z = (np.asarray(a, float) for a in (x, y, z))
    out = []
    for u in sorted(set(labels.tolist())):
        keep = labels != u
        xs, ys, zs, ls = x[keep], y[keep], z[keep], labels[keep]
        lo, hi = cluster_bootstrap_ci(ls, lambda k: partial_corr(xs[k], ys[k], zs[k]),
                                      n_boot=n_boot, seed=seed)
        out.append((u, int(keep.sum()), len(set(ls.tolist())), partial_corr(xs, ys, zs), lo, hi))
    return out
