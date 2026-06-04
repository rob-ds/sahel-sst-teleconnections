"""Smoke tests: the package and core modules import and expose their public API."""

import importlib

import pytest


def test_package_imports():
    assert importlib.import_module("sahelsst").__version__


@pytest.mark.parametrize(
    "module",
    [
        "sahelsst.core",
        "sahelsst.core.mca",
        "sahelsst.core.regression",
        "sahelsst.core.filtering",
        "sahelsst.core.masking",
        "sahelsst.core.stats",
    ],
)
def test_core_modules_importable(module):
    importlib.import_module(module)


def test_core_public_api():
    import sahelsst.core as core

    for name in ("mca", "regression_map", "regression_diff", "lowpass_butter",
                 "interannual", "drop_nan_columns", "benjamini_hochberg"):
        assert hasattr(core, name), name
