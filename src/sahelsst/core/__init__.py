"""Core statistics: MCA/SVD, regression maps, significance, filtering, masking.

Faithful re-implementation of ``MCA_functions/*.m`` with the methodological
improvements tracked in ``docs/methodology_decisions.md`` (D-1 … D-8).
"""

from __future__ import annotations

from .filtering import interannual, lowpass_butter
from .masking import drop_nan_columns, restore_nan_columns
from .mca import McaResult, mca
from .regression import (
    RegressionMap,
    montecarlo_significance,
    regression_diff,
    regression_map,
)
from .stats import benjamini_hochberg, effective_sample_size, lag1_autocorr

__all__ = [
    "McaResult",
    "RegressionMap",
    "benjamini_hochberg",
    "drop_nan_columns",
    "effective_sample_size",
    "interannual",
    "lag1_autocorr",
    "lowpass_butter",
    "mca",
    "montecarlo_significance",
    "regression_diff",
    "regression_map",
    "restore_nan_columns",
]
