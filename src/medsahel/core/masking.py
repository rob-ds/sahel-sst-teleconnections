"""NaN handling between gridded fields and the (time, space) matrices used by the SVD.

Port of ``removeNaN2.m`` (D-8): vectorised replacement of the original loop.

STUB: implement alongside the rest of core (trivial, D-8).
"""

from __future__ import annotations

import numpy as np


def drop_nan_columns(field: np.ndarray):
    """Drop space columns that contain any NaN.

    Parameters
    ----------
    field
        Array shaped ``(time, space)``.

    Returns
    -------
    valid_field
        ``field`` restricted to fully-valid columns.
    valid_mask
        Boolean mask over ``space`` (True where kept), to reinsert results on the full grid.

    MATLAB reference: ``removeNaN2.m``. See D-8.
    """
    raise NotImplementedError("Implement as ~np.isnan(field).any(axis=0) (D-8).")
