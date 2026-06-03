"""Regression maps onto MCA expansion coefficients, with significance.

Ports of ``RGttest.m``, ``RGvarsig.m``, ``difRGttest1/2.m``,
``RgMontecarlo(2).m``, ``difRgMontecarlo.m``. Pending decisions:
  * D-2 — replace the paired t-test by a proper coefficient/permutation test.
  * D-3 — deprecate ttest2-of-products difference test in favour of Monte Carlo.
  * D-4 — Monte Carlo: >=1000 permutations, fixed seed, vectorised.
  * D-6 — unify on a single significance method (optional field-significance / FDR).

STUB: not implemented until D-2/D-3/D-4/D-6 are approved.
"""

from __future__ import annotations

import numpy as np


def regression_map(u: np.ndarray, field: np.ndarray, *, level: float = 95.0, **kwargs):
    """Regression of ``field`` (time, space) onto index ``u`` (time,), with significance.

    MATLAB reference: ``RGttest.m`` / ``RGvarsig.m``. See D-2, D-4, D-6.
    """
    raise NotImplementedError("Pending approval of D-2/D-4/D-6.")


def regression_diff(u1, field1, u2, field2, *, level: float = 95.0, **kwargs):
    """Significance of the difference between two regression maps.

    MATLAB reference: ``difRGttest1/2.m`` / ``difRgMontecarlo.m``. See D-3, D-4.
    """
    raise NotImplementedError("Pending approval of D-3/D-4.")


def montecarlo_significance(u, field, *, n_permutations: int = 1000, seed: int | None = None):
    """Permutation-based significance of a regression map (two-tailed).

    MATLAB reference: ``RgMontecarlo2.m``. See D-4.
    """
    raise NotImplementedError("Pending approval of D-4.")
