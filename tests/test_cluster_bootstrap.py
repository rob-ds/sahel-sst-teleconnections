"""Contract tests for the cluster bootstrap behind Figs. 8, S15 and 10.

Two things must stay true:

* the DEFAULT clustering (one cluster per system) reproduces the published intervals, so
  the `cluster_key` generalisation added for the centre-level robustness check cannot
  silently move a number that is already in a caption;
* the Fig. 10 bootstrap resamples exactly the systems that contribute rows to the statistic,
  with no empty "ghost" cluster (NCEP has no q850, hence no fidelity, hence no rows).

The data-backed tests read `data/interim/metrics/`, which lives on an external disk, and
skip when it is not mounted. The first test is pure unit and always runs.
"""

import csv
import importlib
import sys
from pathlib import Path

import numpy as np
import pytest

from sahelsst import config as C
from sahelsst import systems as SY
from sahelsst.core import stats as ST

ROOT = Path(__file__).resolve().parents[1]

N_BOOT, SEED = 1000, 0                      # identical to the emitting scripts
NEEDED = ("meanstate_bias.csv", "fig7_stats.csv", "figS16_stats.csv", "a2_skill_link.csv",
          "acc_a2.csv", "mechanism.csv", "mechanism_local.csv", "metrics.csv")

try:
    MDIR = C.data_dir("interim", C.load_config()) / "metrics"
    HAVE_DATA = all((MDIR / f).exists() for f in NEEDED)
except Exception:                            # no config / no local paths on this machine
    MDIR, HAVE_DATA = None, False

needs_data = pytest.mark.skipif(
    not HAVE_DATA, reason="data/interim/metrics not available (external disk not mounted)")


# --------------------------------------------------------------------------- #
# Pure unit: the cluster_key parameter only relabels
# --------------------------------------------------------------------------- #
def test_cluster_key_matches_premapped_labels():
    """`cluster_key=f` must equal passing labels already mapped through `f`."""
    rng = np.random.default_rng(3)
    labels = np.repeat([f"sys{i}" for i in range(8)], 3)
    values = rng.normal(size=labels.size)

    def stat(idx):
        return float(values[idx].mean())

    def key(label):
        return label[:4] + str(int(label[3:]) // 2)      # pair the systems up

    with_key = ST.cluster_bootstrap_ci(labels, stat, n_boot=200, seed=SEED, cluster_key=key)
    premapped = ST.cluster_bootstrap_ci([key(v) for v in labels], stat, n_boot=200, seed=SEED)
    assert with_key == premapped

    # and the default must leave the labels alone
    assert (ST.cluster_bootstrap_ci(labels, stat, n_boot=200, seed=SEED)
            == ST.cluster_bootstrap_ci(labels, stat, n_boot=200, seed=SEED, cluster_key=str))


# --------------------------------------------------------------------------- #
# Figs. 8 and S15: the default clustering must land on the published interval exactly
# --------------------------------------------------------------------------- #
def _bias_ci(rec, term_col, fid_col="mech"):
    a = np.array([float(r["acc"]) for r in rec])
    x = np.array([float(r[term_col]) for r in rec])
    y = np.array([float(r[fid_col]) for r in rec])
    return ST.cluster_bootstrap_ci([r["system"] for r in rec],
                                   lambda k: ST.partial_corr(x[k], y[k], a[k]),
                                   n_boot=N_BOOT, seed=SEED)


def _bias_rows():
    return list(csv.DictReader(open(MDIR / "meanstate_bias.csv")))


@needs_data
@pytest.mark.parametrize("basin", ["PAC", "ATL", "MED", "POOLED"])
def test_fig7_default_reproduces_published_interval(basin):
    rec = _bias_rows()
    sub = rec if basin == "POOLED" else [r for r in rec if r["basin"] == basin]
    lo, hi = _bias_ci(sub, "b_mfc")
    pub = {r["basin"]: r for r in csv.DictReader(open(MDIR / "fig7_stats.csv"))}[basin]
    assert lo == float(pub["ci_lo"])
    assert hi == float(pub["ci_hi"])


@needs_data
@pytest.mark.parametrize("term,col,basin", [("dynamic", "b_mfc_dyn", "PAC"),
                                            ("transient", "b_mfc_trans", "POOLED")])
def test_figS16_default_reproduces_published_interval(term, col, basin):
    rec = _bias_rows()
    sub = rec if basin == "POOLED" else [r for r in rec if r["basin"] == basin]
    lo, hi = _bias_ci(sub, col)
    pub = {(r["term"], r["basin"]): r
           for r in csv.DictReader(open(MDIR / "figS16_stats.csv"))}[(term, basin)]
    assert lo == float(pub["ci_lo"])
    assert hi == float(pub["ci_hi"])


# --------------------------------------------------------------------------- #
# Fig. 10: interval reproduced, and the clusters are the systems that carry data
# --------------------------------------------------------------------------- #
def _fig9_table():
    """The link table Fig. 10's statistics run on, rebuilt from the on-disk CSVs."""
    import pandas as pd
    # Fig. 10's bootstrap lives in the emitting script, not in the package; import it from
    # there rather than restating it, so a change to it cannot slip past this test.
    if str(ROOT / "scripts") not in sys.path:
        sys.path.insert(0, str(ROOT / "scripts"))
    mod = importlib.import_module("29_rain_skill_a2")
    cfg = C.load_config()
    met, fid = mod.load_link_table(cfg, False)
    a2 = pd.read_csv(MDIR / "acc_a2.csv")
    d0 = (a2.rename(columns={"acc_a2": "skill"})
          .merge(met, on=["system", "basin", "lead"], how="left")
          .merge(fid, on=["system", "basin", "lead"], how="left"))
    return mod, d0


@needs_data
@pytest.mark.parametrize("scope", ["ATL", "POOLED"])
def test_fig9_default_reproduces_published_interval(scope):
    import pandas as pd
    mod, d0 = _fig9_table()
    d = d0 if scope == "POOLED" else d0[d0.basin == scope]
    ci = mod.cluster_bootstrap(d, within=False, n_boot=N_BOOT, seed=SEED)
    pub = pd.read_csv(MDIR / "a2_skill_link.csv")
    pub = pub[(pub.metric == "a2") & (pub.partition == "primary-45")].set_index("scope")
    # rebuilt from acc_a2.csv rather than recomputed from the processed fields, so the CSV
    # round-trip can move a percentile by an ulp; the clustering itself must be unchanged
    for term in ("r_part", "fid_g_sst", "sst_g_fid"):
        assert abs(ci[term][0] - pub.loc[scope, f"{term}_lo"]) < 1e-12
        assert abs(ci[term][1] - pub.loc[scope, f"{term}_hi"]) < 1e-12


@needs_data
def test_fig9_clusters_are_the_systems_with_data():
    """No ghost cluster: every resampled system contributes rows to the statistic."""
    mod, d0 = _fig9_table()
    complete = mod.complete_cases(d0)
    assert complete.system.nunique() < d0.system.nunique(), (
        "expected at least one system without fidelity, otherwise this test proves nothing")
    for scope in ("PAC", "ATL", "MED", "POOLED"):
        d = d0 if scope == "POOLED" else d0[d0.basin == scope]
        kept = mod.complete_cases(d)
        for system in kept.system.unique():
            assert len(kept[kept.system == system]) > 0
        assert kept.system.nunique() == 15
        assert len(kept) == (135 if scope == "POOLED" else 45)


@needs_data
def test_fig9_published_cluster_count_matches_cells():
    """Every row of a2_skill_link.csv: n cells = n_clusters x 3 leads x (1 or 3 basins)."""
    import pandas as pd
    pub = pd.read_csv(MDIR / "a2_skill_link.csv")
    assert "n_clusters" in pub.columns
    for _, r in pub.iterrows():
        n_basins = 1 if r.scope in ("PAC", "ATL", "MED") else 3
        assert r.n == r.n_clusters * 3 * n_basins, r.to_dict()
    n45 = pub[pub.n == 45]
    assert len(n45) and (n45.n_clusters == 15).all()


@needs_data
def test_centre_mapping_covers_every_system_in_the_analysis():
    systems = {r["system"] for r in _bias_rows()}
    assert systems <= set(SY.CENTRES), f"unmapped systems: {systems - set(SY.CENTRES)}"
    assert len({SY.centre(s) for s in systems}) == 9
