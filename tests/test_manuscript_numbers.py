"""Regression test of the manuscript numbers against `tests/reference/manuscript_numbers.csv`.

The numbers are regenerated from `data/interim` by `scripts/manuscript_numbers.py`. A public clone
has no such data, so those tests are skipped there; a file missing from a present `data/interim`
fails instead, because that is a real regression.
"""

import importlib
import sys
from pathlib import Path

import pytest

from sahelsst import config as C

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "scripts") not in sys.path:
    sys.path.insert(0, str(ROOT / "scripts"))

MN = importlib.import_module("manuscript_numbers")
CFG = C.load_config()
HAS_INTERIM = (C.data_dir("interim", CFG) / "metrics").is_dir()
HAS_RAW_GPCC = (C.data_dir("raw", CFG) / "gpcc").is_dir()

requires_interim = pytest.mark.skipif(not HAS_INTERIM, reason="data/interim is absent")


def _row(number_id, value, tolerance="0.005"):
    return dict(id=number_id, description="", value=value, tolerance=tolerance)


def test_compare_accepts_a_number_quoted_unchanged():
    assert MN.compare([_row("a", "0.6449")], [_row("a", "0.64")]) == []


def test_compare_rejects_a_number_that_would_be_quoted_differently():
    assert len(MN.compare([_row("a", "0.6451")], [_row("a", "0.64")])) == 1


def test_compare_rejects_a_changed_count():
    assert len(MN.compare([_row("a", "46", "0")], [_row("a", "45", "0")])) == 1


def test_compare_rejects_a_zero_that_changes_sign():
    assert len(MN.compare([_row("a", "0.00")], [_row("a", "-0.00")])) == 1


def test_compare_reports_added_and_removed_numbers():
    assert len(MN.compare([_row("a", "1")], [_row("b", "1")])) == 2


def test_a_median_over_cells_is_not_a_count():
    assert not MN._is_count("sst_acc_median_all_cells")
    assert MN._is_count("mechanism_combined_robust_cells")
    assert MN._is_count("footprint_composite_n_systems_lead1")


@pytest.mark.requires_interim
@requires_interim
@pytest.mark.parametrize("group", list(MN.GROUPS))
def test_group_matches_reference(group):
    if group == "undefined_precip" and not HAS_RAW_GPCC:
        pytest.skip("raw GPCC is absent")
    reference = [r for r in MN.read_reference() if r["id"].split(":")[0] == group]
    assert reference, f"no reference rows for {group}"
    problems = MN.compare(MN.collect(group, CFG), reference)
    assert not problems, "\n".join(problems)
