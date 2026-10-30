#!/usr/bin/env python
"""Table S1 (D-19) — sensitivity of the SST GATE: does the fidelity conclusion change if the gate
also requires amplitude (σ-ratio / MSSS) besides phase (ACC)?  (Decision 2026-06-24: OUTPUT =
TABLE, not figure — the result is 18 numbers; the bar figure was retired.)

D-19 sets the gate = **ACC alone** (predictability of the forcing; amplitude is calibratable and
U,V fidelity is insensitive to amplitude). Robustness test: re-apply three gates and check that the
**per-basin verdict does not change** (PAC reproduces the mechanism; ATL/MED do not), so that the
ACC-alone choice is not what sustains the result:
    G_ACC   = significant ACC (current gate)
    G_σ     = G_ACC  ∧  σ-ratio ∈ [0.5, 1.5]   ("reasonable" amplitude)
    G_MSSS  = G_ACC  ∧  MSSS_index > 0          (beats climatology)

For each gate: no. of cells passing, fraction with robust MECHANISM (CI95 ∌ 0) and corr(ACC, fid)
— per basin and pooled. The thesis: tightening by amplitude above all **empties MED** (its σ-ratio
is low), which WOULD ERASE the central "skill without mechanism" contrast → confirms that ACC-alone
is the principled choice (not circular). σ-ratio recomputed as in the Taylor (script 20); MSSS_index
from the screening.

Usage:  conda run -n sahelsst python scripts/27_gate_sensitivity.py
      conda run -n sahelsst python scripts/27_gate_sensitivity.py --table-only   # .md from the CSV
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import xarray as xr

from sahelsst import config as C
from sahelsst.analysis import screening as SC
from sahelsst.analysis import sst_skill as S
from sahelsst.analysis import mechanism as ME
from sahelsst.preprocess import pipeline as P

BASINS = ("PAC", "ATL", "MED")
GATES = ("G_ACC", "G_σ", "G_MSSS")
# Gate labels as written to gate_sensitivity.csv (the join key between the CSV and Table S1).
GATE_LABEL = {"G_ACC": "ACC", "G_σ": "ACC∧σ∈[0.5,1.5]", "G_MSSS": "ACC∧MSSS>0"}
# Full basin names as the manuscript spells them; the supplement carries no internal codes.
BASIN_NAME = {"PAC": "tropical Pacific", "ATL": "tropical Atlantic", "MED": "Mediterranean"}
# The same names as table labels (row headers), capitalised as in Table S3; prose keeps BASIN_NAME.
BASIN_LABEL = {"PAC": "Tropical Pacific", "ATL": "Tropical Atlantic", "MED": "Mediterranean"}


def write_table_s1(csv_path: Path, md_path: Path, detrend: bool) -> None:
    """Table S1 Markdown, read from gate_sensitivity.csv and nothing else.

    The robust fraction is n_robust / n_pass from the integer counts, never the 3-decimal
    `robust_frac` column, so the percentage is rounded once.
    """
    with open(csv_path, newline="") as fh:
        cells = {(r["basin"], r["gate"]): (int(r["n_pass"]), int(r["n_robust"]))
                 for r in csv.DictReader(fh)}
    bn = BASIN_NAME
    with open(md_path, "w") as fh:
        filt = "detrended" if detrend else "full signal"
        fh.write(f"**Table S1 — SST gate sensitivity ({filt}).** Tightening the gate with "
                 f"an amplitude criterion (σ-ratio or MSSS) shrinks N, but the per-basin mechanism "
                 f"verdict is unchanged ({bn['PAC']} ~all robust; {bn['ATL']} none; "
                 f"{bn['MED']} only the skilful systems).\n\n")
        fh.write("| Basin | Cells passing (ACC / ACC + σ / ACC + MSSS) "
                 "| Robust mechanism (ACC / ACC + σ / ACC + MSSS) |\n")
        fh.write("|---|---|---|\n")
        for b in BASINS:
            cnt = [cells[(b, GATE_LABEL[g])] for g in GATES]
            nn = "/".join(str(n) for n, _ in cnt)
            ff = "/".join(f"{k / n:.0%}" if n else "—" for n, k in cnt)
            fh.write(f"| {BASIN_LABEL[b]} | {nn} | {ff} |\n")


def _decomp(cfg, basin, system, lead, o_idx):
    spec = SC.basin_spec(cfg, basin)
    h = SC.crop_basin(SC.load_sst(system, lead, cfg), spec)
    h_idx = P.region_mean(h, spec["box"], spec.get("excludes"))
    hi, oi = xr.align(h_idx, o_idx, join="inner")
    return S.msss(hi.values, oi.values)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--detrend", action="store_true")
    ap.add_argument("--table-only", action="store_true",
                    help="rewrite Table S1 from the existing gate_sensitivity CSV; recompute nothing")
    args = ap.parse_args()
    cfg = C.load_config()
    suffix = "_detrend" if args.detrend else ""
    idir = C.data_dir("interim", cfg)
    csv_out = idir / "metrics" / f"gate_sensitivity{suffix}.csv"
    md_out = C.repo_root() / "docs" / f"table_S1_gate_sensitivity{suffix}.md"
    if args.table_only:
        write_table_s1(csv_out, md_out, args.detrend)
        print(f"OK -> {md_out}  (from {csv_out})")
        return 0
    scr = {(r["system"], r["basin"], r["lead"]): r for r in csv.DictReader(
        open(idir / "screening" / f"sst_screening{suffix}.csv"))}
    comb = ME.combined_mechanism(cfg, detrend=args.detrend)
    bmech = {(r["system"], r["basin"], r["lead"]): r for r in csv.DictReader(
        open(idir / "metrics" / f"mechanism_boot_combined{suffix}.csv"))}   # was unsuffixed
    ME.check_join(set(scr) & set(comb) & set(bmech),
                  {f"sst_screening{suffix}": scr, f"mechanism{suffix}": comb,
                   f"mechanism_boot_combined{suffix}": bmech},
                  label=f"27 screening x mechanism x boot{suffix}")

    systems = SC.list_systems(cfg)
    rec = []
    for b in BASINS:                                    # obs per basin (cache) for σ-ratio
        spec = SC.basin_spec(cfg, b)
        o = SC.crop_basin(SC.load_obs_sst(cfg), spec)
        o_idx = P.region_mean(o, spec["box"], spec.get("excludes"))
        for s in systems:
            for ld in (1, 2, 3):
                k = (s, b, str(ld))
                if k not in scr or k not in comb or k not in bmech:
                    continue
                try:
                    d = _decomp(cfg, b, s, ld, o_idx)
                except Exception as exc:  # noqa: BLE001
                    print(f"  [skip] {s} {b} L{ld}: {exc}"); continue
                rec.append(dict(
                    system=s, basin=b, lead=ld,
                    acc=float(scr[k]["acc_index"]), msss=float(scr[k]["msss_index"]),
                    sigma=float(d.sigma_ratio), passes_acc=(scr[k]["passes"] == "True"),
                    mech=float(comb[k]["mean"]),
                    mech_robust=ME.is_robust(bmech[k]["mean_lo"])))   # single rule: CI lo > 0

    def gate(r, g):
        if not r["passes_acc"]:
            return False
        if g == "G_σ":
            return 0.5 <= r["sigma"] <= 1.5
        if g == "G_MSSS":
            return r["msss"] > 0
        return True

    # ---- sensitivity table ----
    print(f"\n=== Gate sensitivity (signal {'detrend' if args.detrend else 'full'}) ===")
    print(f"{'scope':7s} {'gate':10s}  {'N pass':>7s}  {'mech-robust':>12s}  {'corr(ACC,mech)':>15s}")
    counts = {b: {} for b in BASINS}; robust = {b: {} for b in BASINS}
    for scope in ("PAC", "ATL", "MED", "POOLED"):
        sub0 = rec if scope == "POOLED" else [r for r in rec if r["basin"] == scope]
        for g in GATES:
            sub = [r for r in sub0 if gate(r, g)]
            n = len(sub)
            nrob = sum(r["mech_robust"] for r in sub)
            frac = nrob / n if n else float("nan")
            if n >= 4:
                cc = np.corrcoef([r["acc"] for r in sub], [r["mech"] for r in sub])[0, 1]
            else:
                cc = float("nan")
            print(f"{scope:7s} {g:10s}  {n:7d}  {nrob:4d}/{n:<3d} {frac:4.0%}  {cc:+15.2f}")
            if scope != "POOLED":
                counts[scope][g] = n; robust[scope][g] = frac
        print()

    # ---- supplementary TABLE S1 (table sequence; no figure, decision 2026-06-24): CSV + markdown
    # ----
    with open(csv_out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["basin", "gate", "n_pass", "n_robust", "robust_frac"])
        for b in BASINS:
            for g in GATES:
                sub = [r for r in rec if r["basin"] == b and gate(r, g)]
                w.writerow([b, GATE_LABEL[g], len(sub), sum(r["mech_robust"] for r in sub),
                            f"{robust[b][g]:.3f}"])
    write_table_s1(csv_out, md_out, args.detrend)
    print(f"OK -> {csv_out}")
    print(f"OK -> {md_out}  (Table S1 of the supplement; figure retired)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
