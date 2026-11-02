#!/usr/bin/env python
"""Does NorCPM1 sit inside the C3S spread, and do the cross-system results need it?

(1) Every headline per-cell metric, per basin and lead: NorCPM1's value, its rank among the systems
    that have the metric, and whether it lies within the min-max of the C3S systems that have it.
    CFSv2 has no 850-hPa humidity, so metrics that need it rank 15 systems against 14 C3S ones.
    `rank_high` is 1 for the largest value. `rank_best` is 1 for the best one, where "best" means
    the largest value (`max`), the smallest (`min`, the bias is an RMSE) or the closest to one
    (`one`, amplitude ratio and RPC); the predictable component has no best and stays empty.
(2) The partial correlations of the bias (total term) and rainfall-skill analyses recomputed
    without NorCPM1, with the same statistics and cluster bootstrap as the emitting scripts
    (n=1000, seed 0). The results are asserted against the sensitivity rows those scripts already
    wrote (`fig7_loso.csv`, partition `sample3.5-42` of `a2_skill_link.csv`).

Outputs (data/interim/metrics/):
  norcpm1_vs_c3s.csv             metric x basin x lead
  norcpm1_vs_c3s_summary.csv     metric x basin: cells inside the C3S range and median rank
  partial_r_without_norcpm1.csv  full sample against the sample without NorCPM1

Usage:
    python scripts/norcpm1_vs_c3s.py
"""
from __future__ import annotations

import argparse
import importlib
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import pandas as pd

from sahelsst import config as C
from sahelsst.core import stats as ST

BASINS = ("PAC", "ATL", "MED")
KEYS = ["system", "basin", "lead"]
TARGET = "norcpm1"
N_BOOT, SEED = 1000, 0                      # identical to the emitting scripts
TOL = 1e-12


def _per_cell(cfg):
    """{metric: (DataFrame[system, basin, lead, value], direction of "best", source)}."""
    idir = C.data_dir("interim", cfg)
    M = idir / "metrics"
    scr = pd.read_csv(idir / "screening" / "sst_screening.csv")
    tay = pd.read_csv(idir / "screening" / "taylor_points.csv")
    pts = pd.read_csv(M / "fig6_points.csv")
    rpc = pd.read_csv(M / "rpc_amplitude.csv")
    bias = pd.read_csv(M / "meanstate_bias.csv")
    a2 = pd.read_csv(M / "acc_a2.csv")
    return {
        "sst_acc": (scr, "acc_index", "max", "sst_screening.csv"),
        "amplitude_ratio": (tay, "sigma_ratio", "one", "taylor_points.csv"),
        "msss": (scr, "msss_index", "max", "sst_screening.csv"),
        "fidelity_large": (pts, "large", "max", "fig6_points.csv"),
        "fidelity_local": (pts, "local", "max", "fig6_points.csv"),
        "fidelity_combined": (pts, "mech_mean", "max", "fig6_points.csv"),
        "footprint_structure": (pts, "fp_structure", "max", "fig6_points.csv"),
        "mean_state_bias": (bias, "b_mfc", "min", "meanstate_bias.csv"),
        "rpc": (rpc, "rpc", "one", "rpc_amplitude.csv"),
        "pc": (rpc, "pc", None, "rpc_amplitude.csv"),
        "rainfall_skill": (a2, "acc_a2", "max", "acc_a2.csv"),
    }, scr


def _rank(values, target, best):
    """1-based ranks of `target` among `values`, from the largest and from the best."""
    v = np.asarray(values, float)
    rank_high = int((v > target).sum()) + 1
    if best is None:
        return rank_high, np.nan
    score = {"max": v, "min": -v, "one": -np.abs(v - 1.0)}[best]
    t = {"max": target, "min": -target, "one": -abs(target - 1.0)}[best]
    return rank_high, int((score > t).sum()) + 1


def cell_table(cfg):
    metrics, scr = _per_cell(cfg)
    rows = []
    for name, (df, col, best, src) in metrics.items():
        for b in BASINS:
            for ld in (1, 2, 3):
                d = df[(df.basin == b) & (df.lead == ld)].dropna(subset=[col])
                sel = d[d.system == TARGET]
                if sel.empty:
                    raise SystemExit(f"{name}: no NorCPM1 value at {b} L{ld}")
                val = float(sel[col].iloc[0])
                c3s = d[d.system != TARGET][col].astype(float)
                rh, rb = _rank(d[col].astype(float), val, best)
                rows.append(dict(metric=name, basin=b, lead=ld, norcpm1=val, rank_high=rh,
                                 rank_best=rb, n_systems=len(d), n_c3s=len(c3s),
                                 c3s_min=float(c3s.min()), c3s_max=float(c3s.max()),
                                 c3s_median=float(c3s.median()),
                                 within_c3s_range=bool(c3s.min() <= val <= c3s.max()),
                                 best_is=best or "", source=src))
    # the gate is pass/fail: "within" means at least one C3S system has the same outcome
    for b in BASINS:
        for ld in (1, 2, 3):
            d = scr[(scr.basin == b) & (scr.lead == ld)]
            c3s = d[d.system != TARGET]
            ok = bool(d[d.system == TARGET].passes.iloc[0])
            rows.append(dict(metric="sst_gate_pass", basin=b, lead=ld, norcpm1=float(ok),
                             rank_high=np.nan, rank_best=np.nan, n_systems=len(d),
                             n_c3s=len(c3s), c3s_min=float(c3s.passes.min()),
                             c3s_max=float(c3s.passes.max()),
                             c3s_median=np.nan, n_c3s_passing=int(c3s.passes.sum()),
                             within_c3s_range=bool((c3s.passes == ok).any()),
                             best_is="", source="sst_screening.csv"))
    return pd.DataFrame(rows)


def summary_table(cells):
    rows = []
    for (metric, basin), g in cells.groupby(["metric", "basin"], sort=False):
        rows.append(dict(metric=metric, basin=basin, n_leads=len(g),
                         n_within_c3s_range=int(g.within_c3s_range.sum()),
                         leads_outside=" ".join(str(x) for x in g.lead[~g.within_c3s_range]),
                         median_rank_best=g.rank_best.median(), n_systems=int(g.n_systems.iloc[0])))
    return pd.DataFrame(rows)


def _flag(lo, hi):
    return bool(lo > 0 or hi < 0)


def _record(analysis, scope, nf, rf, lof, hif, nw, rw, low, hiw):
    return dict(analysis=analysis, scope=scope, n_full=nf, r_full=rf, ci_lo_full=lof, ci_hi_full=hif,
                n_without=nw, r_without=rw, ci_lo_without=low, ci_hi_without=hiw, delta_r=rw - rf,
                excludes_zero_full=_flag(lof, hif), excludes_zero_without=_flag(low, hiw))


def bias_rows(cfg):
    """Total-bias partial r, as `25_meanstate_bias_map.py`, with and without NorCPM1."""
    M = C.data_dir("interim", cfg) / "metrics"
    rec = pd.read_csv(M / "meanstate_bias.csv")
    pub = pd.read_csv(M / "fig7_stats.csv").set_index("basin")
    loso = pd.read_csv(M / "fig7_loso.csv")
    loso = loso[loso.dropped_system == TARGET].set_index("basin")
    rows = []
    for scope in BASINS + ("POOLED",):
        full = rec if scope == "POOLED" else rec[rec.basin == scope]
        d = full[full.system != TARGET]
        x, y, a = d.b_mfc.values, d.mech.values, d.acc.values
        r = ST.partial_corr(x, y, a)
        lo, hi = ST.cluster_bootstrap_ci(d.system.values, lambda k: ST.partial_corr(x[k], y[k], a[k]),
                                         n_boot=N_BOOT, seed=SEED)
        ref = loso.loc[scope]
        assert abs(r - ref.partial_r) < TOL and abs(lo - ref.ci_lo) < TOL and abs(hi - ref.ci_hi) < TOL
        p = pub.loc[scope]
        rows.append(_record("bias_total_vs_fidelity_given_sst", scope, int(p.n), p.partial_r,
                            p.ci_lo, p.ci_hi, len(d), r, lo, hi))
    return rows


def rainfall_rows(cfg):
    """Rainfall-skill partial r, as `29_rain_skill_a2.py`, with and without NorCPM1."""
    mod = importlib.import_module("29_rain_skill_a2")
    M = C.data_dir("interim", cfg) / "metrics"
    link = pd.read_csv(M / "a2_skill_link.csv")
    link = link[link.metric == "a2"]
    pub = link[link.partition == "primary-45"].set_index("scope")
    ref = link[link.partition == "sample3.5-42"].set_index("scope")
    met, fid = mod.load_link_table(cfg, False)
    d0 = (pd.read_csv(M / "acc_a2.csv").rename(columns={"acc_a2": "skill"})
          .merge(met, on=KEYS, how="left").merge(fid, on=KEYS, how="left"))
    d0 = d0[d0.system != TARGET]
    rows = []
    for scope in list(BASINS) + ["POOLED", "POOLED-w"]:
        within = scope == "POOLED-w"
        d = d0 if scope.startswith("POOLED") else d0[d0.basin == scope]
        st = mod._stats_on(d, within=within)
        ci = mod.cluster_bootstrap(d, within=within, n_boot=N_BOOT, seed=SEED)
        for term, label in (("fid_g_sst", "rainfall_skill_fidelity_given_sst"),
                            ("sst_g_fid", "rainfall_skill_sst_given_fidelity")):
            lo, hi = ci[term]
            r = ref.loc[scope]
            assert abs(st[term] - r[term]) < TOL
            assert abs(lo - r[f"{term}_lo"]) < 1e-9 and abs(hi - r[f"{term}_hi"]) < 1e-9
            p = pub.loc[scope]
            rows.append(_record(label, scope, int(p.n), p[term], p[f"{term}_lo"], p[f"{term}_hi"],
                                int(st["n"]), float(st[term]), lo, hi))
    return rows


def main() -> int:
    argparse.ArgumentParser(description=__doc__,
                            formatter_class=argparse.RawDescriptionHelpFormatter).parse_args()
    cfg = C.load_config()
    M = C.data_dir("interim", cfg) / "metrics"
    cells = cell_table(cfg)
    cells.to_csv(M / "norcpm1_vs_c3s.csv", index=False, float_format="%.17g")
    summary_table(cells).to_csv(M / "norcpm1_vs_c3s_summary.csv", index=False, float_format="%.17g")
    pd.DataFrame(bias_rows(cfg) + rainfall_rows(cfg)).to_csv(
        M / "partial_r_without_norcpm1.csv", index=False, float_format="%.17g")
    print(f"OK -> {M}/norcpm1_vs_c3s.csv, norcpm1_vs_c3s_summary.csv, "
          "partial_r_without_norcpm1.csv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
