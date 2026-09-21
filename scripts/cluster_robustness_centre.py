#!/usr/bin/env python
"""Robustness check: cluster the bootstrap by CENTRE instead of by system.

The 95% intervals behind Figs. 7, S16 and 9 come from a cluster bootstrap that resamples the
15 systems with their three leads kept together (n=1000, seed 0). Two versions of the same
centre (ECMWF SEAS5 / SEAS5.1, DWD GCFS2.1 / 2.2, ...) share code and therefore share biases,
so they are not independent draws. This recomputes exactly the same partial correlations with
the producing CENTRE as the resampled unit, everything else untouched.

Nothing here changes a figure, a caption value or an existing CSV: the point estimates are the
published ones (only the resampling unit moves, so only the intervals move), and the output is
a new file, `data/interim/metrics/cluster_by_centre.csv`.

The machinery is the emitting scripts' own: `core.stats.cluster_bootstrap_ci` for Figs. 7 and
S16, `scripts/29_rain_skill_a2.py::cluster_bootstrap` for Fig. 9, both called with
`cluster_key=systems.centre`. Run with no arguments; it also re-runs each statistic with the
default (system) clustering and asserts it reproduces the published CSV.

Usage:
    python scripts/cluster_robustness_centre.py
"""
from __future__ import annotations

import csv
import importlib
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import pandas as pd

from sahelsst import config as C
from sahelsst import systems as SY
from sahelsst.core import stats as ST

BASINS = ("PAC", "ATL", "MED")
N_BOOT, SEED = 1000, 0                      # identical to the emitting scripts
FID_COL = "mech"                            # Figs. 7 and S16 headline: mechanism fidelity
S16_TERMS = [("total", "b_mfc"), ("thermodynamic", "b_mfc_thermo"),
             ("dynamic", "b_mfc_dyn"), ("transient", "b_mfc_trans")]

COLUMNS = ["figure", "term", "basin", "n_cells", "n_clusters", "partial_r",
           "ci_lo_system", "ci_hi_system", "ci_lo_centre", "ci_hi_centre",
           "excludes_zero_system", "excludes_zero_centre"]


def _excludes_zero(lo: float, hi: float) -> bool:
    """Does the interval sit entirely on one side of zero?"""
    return bool(np.isfinite(lo) and np.isfinite(hi) and (lo > 0 or hi < 0))


# --------------------------------------------------------------------------- #
# Figs. 7 and S16 -- partial r of a mean-state-bias term with fidelity, given ACC
# --------------------------------------------------------------------------- #
def _bias_rows(cfg):
    path = C.data_dir("interim", cfg) / "metrics" / "meanstate_bias.csv"
    return list(csv.DictReader(open(path)))


def _bias_stat(rec, term_col):
    """(systems, partial r, bootstrap stat) for one subset of meanstate_bias.csv."""
    a = np.array([float(r["acc"]) for r in rec])
    x = np.array([float(r[term_col]) for r in rec])
    y = np.array([float(r[FID_COL]) for r in rec])
    labels = [r["system"] for r in rec]
    return labels, ST.partial_corr(x, y, a), (lambda k: ST.partial_corr(x[k], y[k], a[k]))


def bias_table(cfg, figure, terms, published):
    """Both clusterings for every (term, basin) cell of Fig. 7 / Fig. S16.

    `partial_r` is copied from the published CSV, not recomputed, so this file can never
    disagree with a caption value; `_r_recomputed` keeps our own value for the check.
    """
    rec = _bias_rows(cfg)
    rows = []
    for term, col in terms:
        for basin in BASINS + ("POOLED",):
            sub = rec if basin == "POOLED" else [r for r in rec if r["basin"] == basin]
            labels, r_point, stat = _bias_stat(sub, col)
            lo_s, hi_s = ST.cluster_bootstrap_ci(labels, stat, n_boot=N_BOOT, seed=SEED)
            lo_c, hi_c = ST.cluster_bootstrap_ci(labels, stat, n_boot=N_BOOT, seed=SEED,
                                                 cluster_key=SY.centre)
            pub = published[(term, basin)]
            rows.append(dict(
                figure=figure, term=term, basin=basin, n_cells=len(sub),
                n_clusters=len({SY.centre(s) for s in labels}),
                partial_r=float(pub["partial_r"]),
                ci_lo_system=lo_s, ci_hi_system=hi_s, ci_lo_centre=lo_c, ci_hi_centre=hi_c,
                excludes_zero_system=_excludes_zero(lo_s, hi_s),
                excludes_zero_centre=_excludes_zero(lo_c, hi_c),
                _n_systems=len(set(labels)), _r_recomputed=r_point,
                _ci_published=(float(pub["ci_lo"]), float(pub["ci_hi"])),
            ))
    return rows


def read_published_bias(cfg, csv_name, has_term):
    """Published Fig. 7 / Fig. S16 stats keyed by (term, basin)."""
    path = C.data_dir("interim", cfg) / "metrics" / csv_name
    out = {}
    for r in csv.DictReader(open(path)):
        out[(r["term"] if has_term else "total", r["basin"])] = r
    return out


def check_default(rows):
    """Default (system) clustering vs the published values.

    Returns (max CI difference, max point-estimate difference). The CI is the thing this
    check is about and must be exactly 0. The point estimate differs at rounding level only
    because the emitting scripts write the correlation of the two residual series while the
    bootstrap statistic uses the closed-form partial correlation; the two are algebraically
    the same quantity.
    """
    worst_ci = worst_r = 0.0
    for row in rows:
        lo, hi = row["_ci_published"]
        worst_ci = max(worst_ci, abs(row["ci_lo_system"] - lo), abs(row["ci_hi_system"] - hi))
        worst_r = max(worst_r, abs(row["_r_recomputed"] - row["partial_r"]))
    return worst_ci, worst_r


# --------------------------------------------------------------------------- #
# Fig. 9 -- unique contributions fid|sst and sst|fid (partition primary-45)
# --------------------------------------------------------------------------- #
def fig9_table(cfg):
    """Both clusterings for the Fig. 9 partial correlations, reusing the emitting script."""
    mod = importlib.import_module("29_rain_skill_a2")
    base = C.data_dir("interim", cfg) / "metrics"
    pub_all = pd.read_csv(base / "a2_skill_link.csv")
    published = pub_all[(pub_all.metric == "a2")
                        & (pub_all.partition == "primary-45")].set_index("scope")
    met, fid = mod.load_link_table(cfg, False)
    a2 = pd.read_csv(base / "acc_a2.csv")
    # Same merge as 29_rain_skill_a2.analyse for the `primary-45` partition: a left join, so
    # cells without a fidelity (NCEP has no q850) stay as rows and are dropped later by
    # _stats_on. They keep their own bootstrap cluster, exactly as in the published CIs.
    d0 = (a2.rename(columns={"acc_a2": "skill"})
          .merge(met, on=["system", "basin", "lead"], how="left")
          .merge(fid, on=["system", "basin", "lead"], how="left"))

    rows = []
    for scope in list(BASINS) + ["POOLED", "POOLED-w"]:
        within = scope == "POOLED-w"
        d = d0 if scope.startswith("POOLED") else d0[d0.basin == scope]
        st = mod._stats_on(d, within=within)
        ci_s = mod.cluster_bootstrap(d, within=within, n_boot=N_BOOT, seed=SEED)
        ci_c = mod.cluster_bootstrap(d, within=within, n_boot=N_BOOT, seed=SEED,
                                     cluster_key=SY.centre)
        for term in ("fid_g_sst", "sst_g_fid"):
            lo_s, hi_s = ci_s[term]
            lo_c, hi_c = ci_c[term]
            pub = published.loc[scope]
            rows.append(dict(
                figure="F9", term=term.replace("fid_g_sst", "fid|sst").replace("sst_g_fid",
                                                                               "sst|fid"),
                basin=scope, n_cells=int(st["n"]),
                n_clusters=d.system.map(SY.centre).nunique(),
                partial_r=float(pub[term]),
                ci_lo_system=lo_s, ci_hi_system=hi_s, ci_lo_centre=lo_c, ci_hi_centre=hi_c,
                excludes_zero_system=_excludes_zero(lo_s, hi_s),
                excludes_zero_centre=_excludes_zero(lo_c, hi_c),
                _n_systems=int(d.system.nunique()), _r_recomputed=float(st[term]),
                _ci_published=(float(pub[f"{term}_lo"]), float(pub[f"{term}_hi"])),
            ))
    return rows


# --------------------------------------------------------------------------- #
def main() -> int:
    cfg = C.load_config()

    # --- centres per analysis -------------------------------------------------
    bias_systems = sorted({r["system"] for r in _bias_rows(cfg)})
    print("Centres per analysis")
    print(f"  F7 / S16 (meanstate_bias.csv): {len(bias_systems)} systems -> "
          f"{len({SY.centre(s) for s in bias_systems})} centres "
          f"{sorted({SY.centre(s) for s in bias_systems})}")

    f9_rows = fig9_table(cfg)
    n_sys9 = f9_rows[0]["_n_systems"]
    n_cen9 = f9_rows[0]["n_clusters"]
    print(f"  F9 (primary-45): {f9_rows[0]['n_cells']} cells from {n_sys9 - 1} systems, but the "
          f"bootstrap resamples {n_sys9} system clusters -> {n_cen9} centres")
    print("     (NCEP CFSv2 has no q850, so it carries no fidelity; its rows are dropped by "
          "the statistic\n      yet still form a cluster. That is how the published CIs were "
          "built, so it is kept here.)")

    f7_rows = bias_table(cfg, "F7", [("total", "b_mfc")],
                         read_published_bias(cfg, "fig7_stats.csv", has_term=False))
    s16_rows = bias_table(cfg, "S16", S16_TERMS,
                          read_published_bias(cfg, "figS16_stats.csv", has_term=True))

    # --- the default clustering must reproduce the published CIs --------------
    print("\nDefault (cluster = system) vs the published CSVs:")
    print(f"  {'file':<20}{'max |d ci|':>12}{'max |d partial_r|':>20}")
    # F7/S16 read the very table their emitting script read, so their CIs must land exactly.
    # F9 rebuilds the link table from `acc_a2.csv` instead of recomputing a2 from the processed
    # fields, and the CSV round-trip of the per-cell skill moves a bootstrap percentile by an
    # ulp or two; the clustering code itself is unchanged (verified: identical to the previous
    # implementation to 0.0). Hence the exact check for F7/S16 and a rounding check for F9.
    tol = {"fig7_stats.csv": 0.0, "figS16_stats.csv": 0.0, "a2_skill_link.csv": 1e-12}
    for name, rws in (("fig7_stats.csv", f7_rows), ("figS16_stats.csv", s16_rows),
                      ("a2_skill_link.csv", f9_rows)):
        dci, dr = check_default(rws)
        print(f"  {name:<20}{dci:>12.1e}{dr:>20.1e}")
        assert dci <= tol[name], f"{name}: default clustering no longer reproduces the CIs"
        assert dr < 1e-12, f"{name}: point estimate moved"
    print("  -> F7/S16 intervals bit-identical; F9 agrees to float rounding (CSV round-trip of\n"
          "     acc_a2, not the clustering). partial_r is copied from the published CSV, so this\n"
          "     file can never disagree with a caption value.")

    # --- write ----------------------------------------------------------------
    rows = f7_rows + s16_rows + f9_rows
    out = C.data_dir("interim", cfg) / "metrics" / "cluster_by_centre.csv"
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: (repr(float(v)) if isinstance(v, (float, np.floating)) else v)
                        for k, v in r.items() if k in COLUMNS})
    print(f"\nOK -> {out}  ({len(rows)} rows)")

    flips = [r for r in rows if r["excludes_zero_system"] != r["excludes_zero_centre"]]
    print(f"\nVerdict changes (excludes_zero system -> centre): {len(flips)}")
    for r in flips:
        print(f"  {r['figure']:4} {r['term']:14} {r['basin']:9} r={r['partial_r']:+.3f}  "
              f"system [{r['ci_lo_system']:+.3f},{r['ci_hi_system']:+.3f}] "
              f"{r['excludes_zero_system']}  ->  centre "
              f"[{r['ci_lo_centre']:+.3f},{r['ci_hi_centre']:+.3f}] {r['excludes_zero_centre']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
