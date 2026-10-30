"""Contract test for the ensemble size behind the RPC finite-ensemble correction (Fig. S16).

The correction de-biases the signal variance by subtracting sigma_noise**2 / N, so N has to be
the number of members that carry data. The CDS pads the `member` dimension to the largest
ensemble a system has at any start month and fills the rest with NaN -- CFSv2 is served with
24 usable members at some start months and 28 at others -- so taking the dimension size would
overstate N and silently under-correct.
"""

import importlib
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]


def _rpc_module():
    if str(ROOT / "scripts") not in sys.path:
        sys.path.insert(0, str(ROOT / "scripts"))
    return importlib.import_module("28_rpc_amplitude")


def _ensemble(n_members, n_years, n_blank, seed=0):
    """(member, year) block where the last `n_blank` members are entirely NaN."""
    rng = np.random.default_rng(seed)
    signal = rng.normal(size=n_years)
    xm = signal[None, :] + rng.normal(scale=0.5, size=(n_members, n_years))
    if n_blank:
        xm[-n_blank:, :] = np.nan
    return xm, signal + rng.normal(scale=0.3, size=n_years)


def test_nmem_counts_populated_members_not_the_dimension():
    mod = _rpc_module()
    xm, ov = _ensemble(n_members=28, n_years=24, n_blank=4)
    out = mod._rpc(xm, ov)
    assert out["nmem"] == 24, "padded members must not count towards N"
    assert xm.shape[0] == 28, "the dimension itself is untouched"


def test_padding_does_not_change_the_correction():
    """Padding a block with all-NaN members must leave every returned number alone."""
    mod = _rpc_module()
    xm, ov = _ensemble(n_members=24, n_years=24, n_blank=0)
    padded = np.vstack([xm, np.full((4, xm.shape[1]), np.nan)])
    a, b = mod._rpc(xm, ov), mod._rpc(padded, ov)
    assert a["nmem"] == b["nmem"] == 24
    for k in ("acc", "pc", "rpc", "sigma_ratio", "pc_corr", "rpc_corr"):
        assert a[k] == pytest.approx(b[k]), k


def test_correction_is_conservative():
    """PC_corr <= PC, hence RPC_corr >= RPC -- the claim the docstring makes."""
    mod = _rpc_module()
    xm, ov = _ensemble(n_members=10, n_years=24, n_blank=0)
    out = mod._rpc(xm, ov)
    assert out["pc_corr"] <= out["pc"]
    assert out["rpc_corr"] >= out["rpc"]


def test_fewer_than_two_populated_members_raises():
    mod = _rpc_module()
    xm, ov = _ensemble(n_members=28, n_years=24, n_blank=27)
    with pytest.raises(ValueError, match="at least|>=2|carrying data"):
        mod._rpc(xm, ov)
