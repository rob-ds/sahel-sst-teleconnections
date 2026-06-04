"""NaN handling between gridded fields and the ``(time, space)`` matrices used by the SVD.

Port of ``removeNaN2.m`` (D-8): vectorised replacement of the original column loop.

The MCA/regression machinery operates on dense ``(time, space)`` matrices with no
missing values. Real fields have land/ocean masks, so some grid columns are NaN for
the whole record. These helpers strip those columns before the analysis and put the
results back on the full grid afterwards.
"""

from __future__ import annotations

import numpy as np


def drop_nan_columns(field: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Drop space columns that contain any NaN.

    Parameters
    ----------
    field
        Array shaped ``(time, space)``.

    Returns
    -------
    valid_field
        ``field`` restricted to fully-valid columns, shape ``(time, n_valid)``.
    valid_mask
        Boolean mask over ``space`` (``True`` where kept), used to reinsert results
        on the full grid with :func:`restore_nan_columns`.

    Notes
    -----
    MATLAB reference: ``removeNaN2.m`` (D-8). The original looped over ``ns`` checking
    ``~isnan(sum(...))``; this is the vectorised equivalent and gives identical results.
    """
    field = np.asarray(field)
    if field.ndim != 2:
        raise ValueError(f"field must be 2-D (time, space); got shape {field.shape}")
    valid_mask = ~np.isnan(field).any(axis=0)
    return field[:, valid_mask], valid_mask


def restore_nan_columns(
    values: np.ndarray, valid_mask: np.ndarray, *, fill: float = np.nan
) -> np.ndarray:
    """Reinsert reduced results onto the full space grid (inverse of :func:`drop_nan_columns`).

    Parameters
    ----------
    values
        Result over the valid columns, shaped ``(n_valid,)`` or ``(rows, n_valid)``.
    valid_mask
        Boolean mask over the full ``space`` (as returned by :func:`drop_nan_columns`).
    fill
        Value placed at the masked-out columns (default NaN, à la ``removeNaN2.m``'s
        ``MNaN = NaN*ones(...)`` template).

    Returns
    -------
    np.ndarray
        Full-grid array with ``values`` at the valid columns and ``fill`` elsewhere.
    """
    values = np.asarray(values, dtype=float)
    valid_mask = np.asarray(valid_mask, dtype=bool)
    n_valid = int(valid_mask.sum())

    if values.ndim == 1:
        if values.shape[0] != n_valid:
            raise ValueError(f"values has {values.shape[0]} entries, mask expects {n_valid}")
        out = np.full(valid_mask.shape[0], fill, dtype=float)
        out[valid_mask] = values
        return out

    if values.ndim == 2:
        if values.shape[1] != n_valid:
            raise ValueError(f"values has {values.shape[1]} columns, mask expects {n_valid}")
        out = np.full((values.shape[0], valid_mask.shape[0]), fill, dtype=float)
        out[:, valid_mask] = values
        return out

    raise ValueError("values must be 1-D or 2-D")
