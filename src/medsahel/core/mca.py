"""Maximum Covariance Analysis (MCA) via SVD.

Port of ``MCA.m``. Pending decisions:
  * D-1 — squared covariance fraction must be ``s**2 / sum(s**2)`` (not ``s / sum(s)``).
  * D-5 — deterministic sign convention to remove the manual sign-fixing step.

STUB: not implemented until D-1 / D-5 are approved (see docs/methodology_decisions.md).
"""

from __future__ import annotations

import numpy as np


def mca(y: np.ndarray, z: np.ndarray, mode: int = 1):
    """Maximum Covariance Analysis between two anomaly fields.

    Parameters
    ----------
    y, z
        Anomaly fields shaped ``(space, time)`` sharing the same time dimension.
        ``y`` is typically the predictor (e.g. SST), ``z`` the predictand (e.g. precip).
    mode
        1-based co-variability mode to return.

    Returns
    -------
    u, v
        Standardised expansion coefficients of ``y`` and ``z`` (length ``time``).
    scf
        Squared covariance fraction of ``mode`` (see D-1).

    MATLAB reference: ``MCA_functions/MCA.m``.
    """
    raise NotImplementedError("Pending approval of D-1/D-5 — see docs/methodology_decisions.md")
