#!/usr/bin/env python
"""Per-basin summary of the headline numbers (one row per metric, PAC / ATL / MED / POOLED).

Reads the CSVs already written by the emitting scripts and recomputes nothing but medians and
counts over them. A value that has a 95% interval in those CSVs carries it in `<scope>_lo` and
`<scope>_hi`; a metric with no meaningful pooled value leaves the POOLED columns empty. `n` is the
number of cells behind a count or median, per basin (the pooled denominator is three times that).

Before writing, the counts and medians are asserted against the panel dumps of the figures that
quote them, so this table cannot drift from them silently.

Output: data/interim/metrics/summary_by_basin.csv

Usage:
    python scripts/summary_by_basin.py
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import pandas as pd

from sahelsst import config as C
from sahelsst.analysis import mechanism as ME

BASINS = ("PAC", "ATL", "MED")
SCOPES = BASINS + ("POOLED",)


def _row(metric, values, n, source):
    """`values`: {scope: value or (value, lo, hi)}; missing scopes stay empty."""
    row = {"metric": metric, "n_per_basin": n, "source": source}
    for s in SCOPES:
        v = values.get(s, (np.nan, np.nan, np.nan))
        v = v if isinstance(v, tuple) else (v, np.nan, np.nan)
        row[s], row[f"{s}_lo"], row[f"{s}_hi"] = v
    return row


def _by_basin(df, fn):
    """{scope: fn(subset)} over each basin and over all rows."""
    return {s: fn(df if s == "POOLED" else df[df.basin == s]) for s in SCOPES}


def _median(df, col):
    return _by_basin(df, lambda d: float(d[col].median()))


def _count(df, mask_col):
    return _by_basin(df, lambda d: int(d[mask_col].sum()))


def build_table(cfg) -> pd.DataFrame:
    """The summary as a DataFrame, asserted against the panel dumps; writes nothing."""
    idir = C.data_dir("interim", cfg)
    M = idir / "metrics"
    rows = []

    # --- observed benchmark ---------------------------------------------------------------
    sc = pd.read_csv(idir / "mca" / "mca_scalars.csv")
    sc = sc[(sc.system == "obs") & (sc["mode"] == 1)].set_index("basin")
    rows.append(_row("obs_r_UZ", {b: sc.loc[b, "r_uv"] for b in BASINS}, 1, "mca_scalars.csv"))
    rows.append(_row("obs_SCF", {b: sc.loc[b, "scf"] for b in BASINS}, 1, "mca_scalars.csv"))

    # --- SST skill --------------------------------------------------------------------------
    scr = pd.read_csv(idir / "screening" / "sst_screening.csv")
    src = "sst_screening.csv"
    rows.append(_row("sst_acc_median_all_cells", _median(scr, "acc_index"), 48, src))
    rows.append(_row("sst_acc_median_lead1", _median(scr[scr.lead == 1], "acc_index"), 16, src))
    rows.append(_row("sst_acc_median_lead3", _median(scr[scr.lead == 3], "acc_index"), 16, src))
    rows.append(_row("sst_gate_pass_cells", _count(scr, "passes"), 48, src))
    tay = pd.read_csv(idir / "screening" / "taylor_points.csv")
    rows.append(_row("amplitude_ratio_median_ensmean", _median(tay, "sigma_ratio"), 48,
                     "taylor_points.csv"))

    # --- mechanism fidelity -----------------------------------------------------------------
    pts = pd.read_csv(M / "fig6_points.csv")
    for col in ("large", "local", "mech"):
        pts[f"{col}_robust"] = ME.is_robust(pts[f"{col}_lo"])
    src = "fig6_points.csv"
    rows.append(_row("mechanism_combined_median", _median(pts, "mech_mean"), 45, src))
    rows.append(_row("mechanism_combined_robust_cells", _count(pts, "mech_robust"), 45, src))
    rows.append(_row("mechanism_large_median", _median(pts, "large"), 45, src))
    rows.append(_row("mechanism_local_median", _median(pts, "local"), 45, src))
    rows.append(_row("mechanism_large_robust_cells", _count(pts, "large_robust"), 45, src))
    rows.append(_row("mechanism_local_robust_cells", _count(pts, "local_robust"), 45, src))

    # --- footprint --------------------------------------------------------------------------
    fc = pd.read_csv(M / "footprint_composite.csv").set_index(["basin", "lead"])
    for ld in (1, 3):
        rows.append(_row(f"footprint_composite_congruence_sahel_lead{ld}",
                         {b: fc.loc[(b, ld), "congruence"] for b in BASINS},
                         "gate-passing systems", "footprint_composite.csv"))
        rows.append(_row(f"footprint_composite_n_systems_lead{ld}",
                         {b: int(fc.loc[(b, ld), "n_systems"]) for b in BASINS},
                         16, "footprint_composite.csv"))
    rows.append(_row("footprint_structure_median", _median(pts, "fp_structure"), 45, src))

    # --- mean-state bias partial correlations ----------------------------------------------
    s16 = pd.read_csv(M / "figS16_stats.csv").set_index(["term", "basin"])
    for term, name in (("total", "total"), ("dynamic", "dynamic"),
                       ("thermodynamic", "thermodynamic"), ("transient", "cross")):
        vals = {s: (s16.loc[(term, s), "partial_r"], s16.loc[(term, s), "ci_lo"],
                    s16.loc[(term, s), "ci_hi"]) for s in SCOPES}
        rows.append(_row(f"partial_r_bias_{name}_vs_fidelity_given_sst", vals, 45,
                         "figS16_stats.csv"))

    # --- amplitude and calibration ----------------------------------------------------------
    f8 = pd.read_csv(M / "fig8_stats.csv").set_index("basin")
    src = "fig8_stats.csv"
    rows.append(_row("amplitude_ratio_median_members",
                     {s: (f8.loc[s, "median_sigma_ratio"], f8.loc[s, "sigma_median_ci_lo"],
                          f8.loc[s, "sigma_median_ci_hi"]) for s in SCOPES}, 48, src))
    rows.append(_row("rpc_median",
                     {s: (f8.loc[s, "median_rpc"], f8.loc[s, "rpc_median_ci_lo"],
                          f8.loc[s, "rpc_median_ci_hi"]) for s in SCOPES}, 48, src))
    rows.append(_row("robustly_overconfident_cells",
                     {s: int(f8.loc[s, "n_rpc_hi_lt_1"]) for s in SCOPES}, 48, src))
    rows.append(_row("robustly_underconfident_cells",
                     {s: int(f8.loc[s, "n_rpc_lo_gt_1"]) for s in SCOPES}, 48, src))

    # --- rainfall skill ---------------------------------------------------------------------
    f9 = pd.read_csv(M / "fig9_stats.csv").set_index("basin")
    rows.append(_row("rainfall_skill_median", {s: f9.loc[s, "median_acc_a2"] for s in SCOPES}, 45,
                     "fig9_stats.csv"))
    link = pd.read_csv(M / "a2_skill_link.csv")
    link = link[(link.metric == "a2") & (link.partition == "primary-45")].set_index("scope")
    for col, name in (("fid_g_sst", "fidelity_given_sst"), ("sst_g_fid", "sst_given_fidelity")):
        vals = {s: (link.loc[s, col], link.loc[s, f"{col}_lo"], link.loc[s, f"{col}_hi"])
                for s in SCOPES}
        rows.append(_row(f"partial_r_rainfall_skill_{name}", vals, 45, "a2_skill_link.csv"))
        rows.append(_row(f"partial_r_rainfall_skill_{name}_basin_means_removed",
                         {"POOLED": (link.loc["POOLED-w", col], link.loc["POOLED-w", f"{col}_lo"],
                                     link.loc["POOLED-w", f"{col}_hi"])}, 45, "a2_skill_link.csv"))

    # --- agreement with the panel dumps -----------------------------------------------------
    f6 = pd.read_csv(M / "fig6_stats.csv")
    stat = lambda panel, basin, name: float(f6[(f6.panel == panel) & (f6.basin == basin)  # noqa: E731
                                              & (f6.statistic == name)].value.iloc[0])
    table = {r["metric"]: r for r in rows}
    for b in BASINS:
        assert table["mechanism_combined_robust_cells"][b] == stat("a", b, "n_robust")
        assert table["mechanism_large_robust_cells"][b] == stat("b", b, "n_large_lo_pos")
        assert table["mechanism_local_robust_cells"][b] == stat("b", b, "n_local_lo_pos")
        assert table["mechanism_large_median"][b] == stat("b", b, "large_median")
        assert table["mechanism_local_median"][b] == stat("b", b, "local_median")
    boot = pd.read_csv(M / "mechanism_boot_combined.csv")
    both = pts.merge(boot, on=["system", "basin", "lead"])
    assert len(both) == 135 and (both.mech_lo - both.mean_lo).abs().max() == 0.0
    f7 = pd.read_csv(M / "fig7_stats.csv").set_index("basin")
    for s in SCOPES:
        assert f7.loc[s, "ci_lo"] == s16.loc[("total", s), "ci_lo"]

    cols = ["metric"] + [c for s in SCOPES for c in (s, f"{s}_lo", f"{s}_hi")] + ["n_per_basin",
                                                                                  "source"]
    return pd.DataFrame(rows)[cols]


def main() -> int:
    argparse.ArgumentParser(description=__doc__,
                            formatter_class=argparse.RawDescriptionHelpFormatter).parse_args()
    cfg = C.load_config()
    table = build_table(cfg)
    out = C.data_dir("interim", cfg) / "metrics" / "summary_by_basin.csv"
    table.to_csv(out, index=False, float_format="%.17g")
    print(f"OK -> {out}  ({len(table)} metrics)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
