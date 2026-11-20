#!/usr/bin/env python
"""Regenerate the numbers quoted in the manuscript and compare them with a committed reference.

`collect` recomputes every group from `data/interim` through the emitting scripts, in memory: it
writes nothing there. Each number is rounded to the decimals the manuscript or the review report
quotes, and the reference keeps that rounded value with a tolerance of half a unit of the last
decimal (zero for counts), so a number passes exactly when it would be quoted unchanged.

Groups: the per-basin summary, Table 2 of the manuscript, predictor independence, stippling
fraction, undefined precipitation points (the only group that also needs raw GPCC), NorCPM1
against the C3S systems, which holds ranks and in-range flags, never NorCPM1's own values, and the
Atlantic footprint structure against the fixed observed windows (Fig. S18).

Reference: tests/reference/manuscript_numbers.csv (id, description, value, tolerance), checked by
tests/test_manuscript_numbers.py.

A group whose input data are missing (no `data/interim`, or no raw GPCC for the undefined
precipitation points) is skipped with a warning; the rest are compared. The report ends with
"N compared, M skipped, K mismatches", and the exit code is non-zero only when K > 0. `--write`
refuses to run while a group is skipped, so the reference never loses rows.

Usage:
    python scripts/manuscript_numbers.py            # compare and report
    python scripts/manuscript_numbers.py --write    # rewrite it, after a deliberate change
"""
from __future__ import annotations

import argparse
import csv
import importlib
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import pandas as pd

from sahelsst import config as C

REFERENCE = Path(__file__).resolve().parents[1] / "tests" / "reference" / "manuscript_numbers.csv"
SCOPES = ("PAC", "ATL", "MED", "POOLED")
FLOAT_EPS = 1e-12                           # rounding noise on the tolerance edge


def _entry(number_id, description, value, decimals):
    text = f"{float(value):.{decimals}f}"
    tolerance = f"{0.5 * 10 ** -decimals:.{decimals + 1}f}" if decimals else "0"
    return dict(id=number_id, description=description, value=text, tolerance=tolerance)


def _is_count(metric):
    """A median over cells is named `..._median_all_cells` but is not a count of them."""
    return (metric.endswith("_cells") and "_median_" not in metric) or "_n_systems_" in metric


def _summary(cfg):
    table = importlib.import_module("summary_by_basin").build_table(cfg)
    out = []
    for _, r in table.iterrows():
        counts = _is_count(r.metric)
        for scope in SCOPES:
            for suffix, label in (("", "value"), ("_lo", "95% lower"), ("_hi", "95% upper")):
                v = r[f"{scope}{suffix}"]
                if pd.notna(v):
                    out.append(_entry(f"summary:{r.metric}:{scope}:{label.split()[-1]}",
                                           f"{r.metric}, {scope}, {label}", v, 0 if counts else 2))
    return out


def _lead1_medians(cfg, basin):
    """Median SCF and rUZ of mode 1 over gate-passing systems at lead 1, as the Fig. 5 panels."""
    idir = C.data_dir("interim", cfg)
    met = pd.read_csv(idir / "metrics" / "metrics.csv")
    gate = met[(met.basin == basin) & (met.lead == 1) & met.acc_passes].system
    sc = pd.read_csv(idir / "mca" / "mca_scalars.csv")
    sc = sc[(sc.basin == basin) & (sc.lead == 1) & (sc["mode"] == 1) & sc.system.isin(gate)]
    return float(sc.scf.median()), float(sc.r_uv.median())


def _table2(cfg):
    """Table 2 in reading order: row by row, then scope, then the metrics sharing a cell."""
    M = C.data_dir("interim", cfg) / "metrics"
    table = importlib.import_module("summary_by_basin").build_table(cfg).set_index("metric")
    f6 = pd.read_csv(M / "fig6_stats.csv")
    f7 = pd.read_csv(M / "fig7_stats.csv").set_index("basin")
    f8 = pd.read_csv(M / "fig8_stats.csv").set_index("basin")
    f9 = pd.read_csv(M / "fig9_stats.csv").set_index("basin")
    lead1 = {b: _lead1_medians(cfg, b) for b in SCOPES[:3]}
    extra = {
        "median_scf_lead1_pct": ({b: 100 * lead1[b][0] for b in SCOPES[:3]}, 0),
        "median_r_uz_lead1": ({b: lead1[b][1] for b in SCOPES[:3]}, 2),
        "structure_vs_fidelity_r": (
            {s: float(f6[(f6.panel == "a") & (f6.basin == s.replace("POOLED", "ALL"))
                         & (f6.statistic == "fit_gate_r")].value.iloc[0]) for s in SCOPES}, 2),
        "partial_slope_per_1e-8": ({b: f7.loc[b, "slope"] * 1e-8 for b in SCOPES[:3]}, 2),
        "median_predictable_component": ({b: f8.loc[b, "median_pc"] for b in SCOPES[:3]}, 2),
        "positive_rainfall_skill_cells": ({s: f9.loc[s, "n_acc_a2_gt_0"] for s in SCOPES}, 0),
        "obs_scf_pct": ({b: 100 * table.loc["obs_SCF", b] for b in SCOPES[:3]}, 0),
    }
    three, four = SCOPES[:3], SCOPES
    rows = [
        (["obs_r_UZ"], three), (["obs_scf_pct"], three),
        (["sst_acc_median_all_cells"], three),
        (["sst_acc_median_lead1", "sst_acc_median_lead3"], four),
        (["sst_gate_pass_cells"], four), (["amplitude_ratio_median_ensmean"], four),
        (["median_scf_lead1_pct"], three), (["median_r_uz_lead1"], three),
        (["footprint_composite_congruence_sahel_lead1",
          "footprint_composite_congruence_sahel_lead3"], three),
        (["mechanism_combined_median"], four), (["mechanism_combined_robust_cells"], four),
        (["mechanism_large_median", "mechanism_local_median"], four),
        (["mechanism_large_robust_cells", "mechanism_local_robust_cells"], four),
        (["footprint_structure_median"], four), (["structure_vs_fidelity_r"], four),
        (["partial_r_bias_total_vs_fidelity_given_sst"], four),
        (["partial_r_bias_dynamic_vs_fidelity_given_sst"], four),
        (["partial_r_bias_thermodynamic_vs_fidelity_given_sst"], four),
        (["partial_r_bias_cross_vs_fidelity_given_sst"], four),
        (["partial_slope_per_1e-8"], three),
        (["amplitude_ratio_median_members"], three), (["rpc_median"], three),
        (["median_predictable_component"], three),
        (["robustly_overconfident_cells", "robustly_underconfident_cells"], four),
        (["rainfall_skill_median"], four), (["positive_rainfall_skill_cells"], four),
        (["partial_r_rainfall_skill_fidelity_given_sst"], four),
        (["partial_r_rainfall_skill_sst_given_fidelity"], four),
    ]
    out = []
    for metrics, scopes in rows:
        for scope in scopes:
            for metric in metrics:
                if metric in extra:
                    values, decimals = extra[metric]
                    out.append(_entry(f"table2:{metric}:{scope}:value",
                                      f"Table 2, {metric}, {scope}", values[scope], decimals))
                    continue
                decimals = 0 if _is_count(metric) else 2
                for suffix, label in (("", "value"), ("_lo", "lower"), ("_hi", "upper")):
                    v = table.loc[metric, f"{scope}{suffix}"]
                    if pd.notna(v):
                        out.append(_entry(f"table2:{metric}:{scope}:{label}",
                                          f"Table 2, {metric}, {scope}, {label}", v, decimals))
    return out


def _predictor_independence(cfg):
    out = []
    for r in importlib.import_module("predictor_independence").build_rows(cfg):
        key = f"{r['coefficient']}:{r['form']}:{r['pair']}"
        for col, decimals in (("r", 2), ("n_eff", 1), ("p_neff", 3), ("p_phase", 3)):
            out.append(_entry(f"predictor_independence:{key}:{col}",
                                   f"Observed {key.replace(':', ' ')}, {col}", r[col], decimals))
    return out


def _stippling_fraction(cfg):
    decimals = dict(n_systems=0, min_systems=0, n_ocean_points=0, n_stippled=0,
                    n_points_all_systems_have_data=0, n_stippled_off_obs_ocean=0,
                    median_systems_with_data=1, median_systems_significant=1,
                    min_system_points_on_obs_ocean=0)
    out = []
    for r in importlib.import_module("sst_stippling_fraction").build_rows(cfg):
        for col, v in r.items():
            if col not in ("basin", "lead"):
                out.append(_entry(f"stippling_fraction:{r['basin']}:L{r['lead']}:{col}",
                                       f"Fig. 5g stippling, {r['basin']}, {col}", v,
                                       decimals.get(col, 2)))
    return out


def _undefined_precip(cfg):
    summary, points = importlib.import_module("undefined_precip_points").build_tables(cfg)
    out = []
    for r in summary:
        for col, v in r.items():
            if col not in ("branch", "domain") and v != "":
                out.append(_entry(f"undefined_precip:{r['branch']}:{r['domain']}:{col}",
                                       f"Undefined GPCC, {r['branch']}, {r['domain']}, {col}",
                                       v, 1 if col[:3] in ("lon", "lat") else 0))
    nonzero = [p["raw_jas_max_mm_day"] for p in points if p["raw_jas_max_mm_day"] > 0]
    out.append(_entry("undefined_precip:max_constant_value_mm_day",
                           "Largest constant non-zero JAS rainfall among undefined points",
                           max(nonzero), 3))
    return out


def _norcpm1_vs_c3s(cfg):
    mod = importlib.import_module("norcpm1_vs_c3s")
    cells = mod.cell_table(cfg)
    out = []
    for r in mod.summary_table(cells).itertuples():
        key = f"{r.metric}:{r.basin}"
        out.append(_entry(f"norcpm1_vs_c3s:{key}:n_systems",
                               f"{r.metric}, {r.basin}: systems compared", r.n_systems, 0))
        outside = r.leads_outside.split()
        for lead in ("1", "2", "3"):
            out.append(_entry(f"norcpm1_vs_c3s:{key}:L{lead}:outside_c3s_range",
                                   f"{r.metric}, {r.basin}, lead {lead}: NorCPM1 outside the C3S "
                                   "min-max (1 = yes)", lead in outside, 0))
        if pd.notna(r.median_rank_best):
            out.append(_entry(f"norcpm1_vs_c3s:{key}:median_rank_best",
                                   f"{r.metric}, {r.basin}: median rank of NorCPM1 over leads",
                                   r.median_rank_best, 0))
    headline = cells[cells.metric != "sst_gate_pass"]
    out.append(_entry("norcpm1_vs_c3s:n_cells_compared",
                           "Metric x basin x lead values compared", len(headline), 0))
    out.append(_entry("norcpm1_vs_c3s:n_cells_outside_c3s_range",
                           "Metric x basin x lead values outside the C3S min-max",
                           (~headline.within_c3s_range).sum(), 0))
    return out


def _partial_r_without_norcpm1(cfg):
    mod = importlib.import_module("norcpm1_vs_c3s")
    out = []
    for r in mod.bias_rows(cfg) + mod.rainfall_rows(cfg):
        key = f"{r['analysis']}:{r['scope']}"
        for col in ("n_full", "n_without", "excludes_zero_full", "excludes_zero_without"):
            out.append(_entry(f"partial_r_without_norcpm1:{key}:{col}",
                                   f"{r['analysis']}, {r['scope']}, {col}", r[col], 0))
        for col in ("r_full", "ci_lo_full", "ci_hi_full", "r_without", "ci_lo_without",
                    "ci_hi_without", "delta_r"):
            out.append(_entry(f"partial_r_without_norcpm1:{key}:{col}",
                                   f"{r['analysis']}, {r['scope']}, {col}", r[col], 2))
    return out


OBS_WINDOWS_FIXED = "footprint_similarity_fixed.csv"
FIXED_WINDOWS = ((1942, 1964), (1965, 1987), (1993, 2016))


def _obs_windows(cfg):
    """Median centred pattern correlation of the systems' Atlantic rainfall footprint over West
    Africa against the observed footprint of each fixed window (written by
    `obs_window_similarity.py --stage fixed`)."""
    table = pd.read_csv(C.data_dir("interim", cfg) / OBS_WINDOWS_FIXED)
    sel = table[(table.basin == "ATL") & (table.field == "rain") & (table.domain == "west_africa")]
    out = []
    for y0, y1 in FIXED_WINDOWS:
        row = sel[(sel.window_start == y0) & (sel.window_end == y1)]
        assert len(row) == 1, f"{OBS_WINDOWS_FIXED}: no single ATL row for {y0}-{y1}"
        out.append(_entry(f"obs_windows:ATL:{y0}-{y1}:median_pattern_corr",
                          f"Fig. S18, ATL footprint structure over West Africa vs observed "
                          f"{y0}-{y1}, median pattern correlation",
                          row.median_pattern_corr.iloc[0], 2))
    return out


GROUPS = {
    "summary": _summary,
    "table2": _table2,
    "predictor_independence": _predictor_independence,
    "stippling_fraction": _stippling_fraction,
    "undefined_precip": _undefined_precip,
    "norcpm1_vs_c3s": _norcpm1_vs_c3s,
    "partial_r_without_norcpm1": _partial_r_without_norcpm1,
    "obs_windows": _obs_windows,
}


def _gpcc_raw_files(cfg):
    """Raw GPCC decade files of 1993-2016, as `undefined_precip_points.build_tables` reads them."""
    paths = (C.data_dir("raw", cfg) / "gpcc").glob("full_data_monthly_v2022_*_10.nc")
    return [p for p in paths if 1991 <= int(p.name.split("_")[4]) <= 2011]


def missing_inputs(group, cfg=None):
    """What a group needs and cannot find, as a short text; None when it can run."""
    cfg = cfg or C.load_config()
    if not (C.data_dir("interim", cfg) / "metrics").is_dir():
        return "data/interim is absent"
    if group == "undefined_precip" and not _gpcc_raw_files(cfg):
        return "raw GPCC files are absent"
    if group == "obs_windows" and not (C.data_dir("interim", cfg) / OBS_WINDOWS_FIXED).is_file():
        return f"{OBS_WINDOWS_FIXED} is absent"
    return None


def collect(group, cfg=None):
    """Regenerated rows of one group."""
    return GROUPS[group](cfg or C.load_config())


def read_reference(path=REFERENCE):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def compare(regenerated, reference):
    """Mismatches between two lists of rows that hold the same group, as readable strings.

    A row passes when the regenerated value lies within the tolerance and, for a reference that
    rounds to zero, has the same sign: "-0.00" and "+0.00" are quoted differently.
    """
    new = {r["id"]: r for r in regenerated}
    ref = {r["id"]: r for r in reference}
    problems = [f"{k}: missing from the reference" for k in new.keys() - ref.keys()]
    problems += [f"{k}: no longer regenerated" for k in ref.keys() - new.keys()]
    for key in new.keys() & ref.keys():
        got, want = float(new[key]["value"]), float(ref[key]["value"])
        within = abs(got - want) <= float(ref[key]["tolerance"]) + FLOAT_EPS
        same_zero = want != 0 or math.copysign(1, got) == math.copysign(1, want)
        if not (within and same_zero):
            problems.append(f"{key}: reference {ref[key]['value']}, regenerated "
                            f"{new[key]['value']}")
    return sorted(problems)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true", help="rewrite the reference file")
    args = ap.parse_args()
    cfg = C.load_config()
    skipped = {g: why for g in GROUPS if (why := missing_inputs(g, cfg))}
    for g, why in skipped.items():
        print(f"WARNING: skipping group {g}: {why}")
    if args.write and skipped:
        print("ERROR: --write needs every group; the reference was not changed")
        return 2
    rows = [r for g in GROUPS if g not in skipped for r in collect(g, cfg)]
    if args.write:
        REFERENCE.parent.mkdir(parents=True, exist_ok=True)
        with open(REFERENCE, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        print(f"OK -> {REFERENCE}  ({len(rows)} numbers)")
        return 0
    reference = read_reference()
    kept = [r for r in reference if r["id"].split(":")[0] not in skipped]
    problems = compare(rows, kept)
    if problems:
        print("\n".join(problems))
    n_skipped = len(reference) - len(kept)
    print(f"{len(rows)} compared, {n_skipped} skipped, {len(problems)} mismatches")
    return 1 if problems else 0


if __name__ == "__main__":
    raise SystemExit(main())
