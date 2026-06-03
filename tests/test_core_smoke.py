"""Smoke tests for the package skeleton.

The real numerical tests (against MATLAB reference baselines in tests/reference/)
arrive with the core implementation, once D-1…D-6 are approved.
"""

import importlib

import pytest


def test_package_imports():
    assert importlib.import_module("medsahel").__version__


@pytest.mark.parametrize(
    "module",
    [
        "medsahel.core.mca",
        "medsahel.core.regression",
        "medsahel.core.filtering",
        "medsahel.core.masking",
    ],
)
def test_core_modules_importable(module):
    importlib.import_module(module)


def test_mca_is_stub_until_approved():
    from medsahel.core.mca import mca

    with pytest.raises(NotImplementedError):
        mca(None, None)
