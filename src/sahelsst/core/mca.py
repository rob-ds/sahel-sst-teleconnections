"""Maximum Covariance Analysis (MCA) via SVD.

Port of ``MCA.m`` with two deliberate, documented divergences:

* **D-1** -- the squared covariance fraction is ``s**2 / sum(s**2)`` (the canonical
  Bretherton et al. 1992 / Wallace et al. 1992 definition, and the one written in the
  manuscript ``SCF_k = lambda_k / sum(lambda_i)`` with ``lambda = s**2``). The original
  ``MCA.m`` returned ``s / sum(s)``, which is mislabelled and numerically different; SCF
  values quoted in the draft/Fig. 1 must be regenerated.
* **D-5** -- the arbitrary SVD sign is fixed by a *deterministic* convention instead of
  the original per-model manual sign-flipping scripts.

The covariance matrix is divided by ``nt - 1`` so the singular values are interpretable
as covariances; this rescaling does not affect the expansion coefficients, the spatial
patterns, or the SCF (a constant factor cancels in all of them).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class McaResult:
    """Result of a single MCA co-variability mode.

    Attributes
    ----------
    u, v
        Standardised expansion coefficients (length ``time``) of the predictor field
        ``y`` and the predictand field ``z`` respectively.
    scf
        Squared covariance fraction of this mode (D-1): ``s_mode**2 / sum(s**2)``.
    mode
        1-based mode index returned.
    left_pattern, right_pattern
        Left/right singular vectors of this mode (spatial loadings of ``y`` and ``z``),
        sign-aligned with ``u``/``v``.
    singular_value
        Singular value of this mode (covariance units, since ``C`` is divided by nt-1).
    scf_all
        Full SCF spectrum (one entry per mode), for tables/scree plots.
    sign
        The +/-1 factor applied by the sign convention (D-5).
    """

    u: np.ndarray
    v: np.ndarray
    scf: float
    mode: int
    left_pattern: np.ndarray
    right_pattern: np.ndarray
    singular_value: float
    scf_all: np.ndarray
    sign: float


def _resolve_sign(
    u: np.ndarray, left_pattern: np.ndarray, sign_reference: np.ndarray | None
) -> float:
    """Deterministic sign convention (D-5).

    Default: make the largest-magnitude left-field loading positive -- fully reproducible
    and independent of any external data. If ``sign_reference`` (a length-``time`` index)
    is given, the sign is instead chosen so ``u`` correlates positively with it, which is
    the physically anchored convention recommended in D-5 (e.g. a Mediterranean SST or
    Sahel rainfall index).
    """
    if sign_reference is not None:
        ref = np.asarray(sign_reference, dtype=float).ravel()
        if ref.shape[0] != u.shape[0]:
            raise ValueError("sign_reference must have the same length as the time axis")
        c = np.corrcoef(u, ref)[0, 1]
        s = np.sign(c)
    else:
        idx = int(np.argmax(np.abs(left_pattern)))
        s = np.sign(left_pattern[idx])
    return 1.0 if s == 0 else float(s)


def mca(
    y: np.ndarray,
    z: np.ndarray,
    mode: int = 1,
    *,
    sign_reference: np.ndarray | None = None,
) -> McaResult:
    """Maximum Covariance Analysis between two anomaly fields.

    Parameters
    ----------
    y, z
        Anomaly fields shaped ``(space, time)`` sharing the same time dimension. ``y`` is
        typically the predictor (e.g. SST), ``z`` the predictand (e.g. precipitation).
        Both must be free of NaN columns (use :func:`sahelsst.core.masking.drop_nan_columns`
        on the ``(time, space)`` view first).
    mode
        1-based co-variability mode to return.
    sign_reference
        Optional length-``time`` index for the deterministic sign convention (D-5).

    Returns
    -------
    McaResult

    Notes
    -----
    MATLAB reference: ``MCA_functions/MCA.m`` (D-1, D-5).
    """
    y = np.asarray(y, dtype=float)
    z = np.asarray(z, dtype=float)
    if y.ndim != 2 or z.ndim != 2:
        raise ValueError("y and z must be 2-D (space, time)")
    if y.shape[1] != z.shape[1]:
        raise ValueError(
            f"y and z must share the time axis; got {y.shape[1]} vs {z.shape[1]} time steps"
        )
    nt = y.shape[1]
    n_modes = min(y.shape[0], z.shape[0])
    if not 1 <= mode <= n_modes:
        raise ValueError(f"mode must be in 1..{n_modes}; got {mode}")
    n = mode - 1

    # Covariance (scatter) matrix between the two fields, normalised so singular values
    # are interpretable as covariances. C = Y Z^T / (nt-1)  -- shape (space_y, space_z).
    c = (y @ z.T) / (nt - 1)

    left, s, right_t = np.linalg.svd(c, full_matrices=False)

    left_vec = left[:, n]          # (space_y,)
    right_vec = right_t[n, :]      # (space_z,)

    # Expansion coefficients (project each field on its singular vector), standardised.
    u = left_vec @ y               # (time,)
    v = right_vec @ z              # (time,)
    u = u / u.std(ddof=1)
    v = v / v.std(ddof=1)

    # D-5: deterministic sign. Flipping a mode flips both singular vectors and both
    # expansion coefficients together, so apply one factor to all four.
    sign = _resolve_sign(u, left_vec, sign_reference)
    u = sign * u
    v = sign * v
    left_vec = sign * left_vec
    right_vec = sign * right_vec

    # D-1: squared covariance fraction = s^2 / sum(s^2).
    scf_all = s**2 / np.sum(s**2)

    return McaResult(
        u=u,
        v=v,
        scf=float(scf_all[n]),
        mode=mode,
        left_pattern=left_vec,
        right_pattern=right_vec,
        singular_value=float(s[n]),
        scf_all=scf_all,
        sign=sign,
    )
