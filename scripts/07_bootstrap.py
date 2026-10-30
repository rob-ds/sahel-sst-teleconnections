#!/usr/bin/env python
"""M4 — year bootstrap (uniform obs↔system) + not-evaluable flag + scatters with CI.

Per cell (system, basin, lead) resamples the 24 years (paired obs↔system, ~1000 replicates)
and gets 95% CI of: m1_structure (pattern-corr @ WAfr, robust PRIMARY), m1_response
(congruence @ Sahel, complementary), acc_index and r_uv.

NOT-EVALUABLE flag (D-12 rev. 2026-06-17): by robustness of the OBSERVED MODE — a basin with
obs SCF (mode 1) < SCF_MIN is marked as unreliable fidelity (the observed teleconnection is not
a dominant mode; e.g. tATL/NSC). More defensible than the footprint FDR (too strict).

Output: data/interim/metrics/bootstrap{,_detrend}.csv (CI per cell) +
bootstrap_reps{,_detrend}.npz (values PER REPLICATE, needed for the CI of multi-model
means: the year draw is SHARED across cells, see note in `_cell_reps`) +
central (Y=structure) and complementary (Y=response) scatters with error bars.

PRIMARY = full signal; `--detrend` = supplement. `--quick` = 200 replicates.
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from sahelsst import config as C
from sahelsst.analysis import screening as SC
from sahelsst.analysis import mca_teleconnection as MT

BASINS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}
MK = {1: "o", 2: "s", 3: "^"}
SCF_MIN = 0.70   # obs SCF threshold to consider the basin evaluable (ATL 0.56 drops out)


def _pct(a):
    return np.nanpercentile(a, [2.5, 50, 97.5])


def _cell_reps(job):
    """Bootstrap of one cell; returns the values PER REPLICATE of the 4 metrics.

    The year draw is SHARED across cells: `bootstrap_fidelity` starts its own
    `default_rng(seed)` with the same seed and the 144 cells have the same 24 years
    (1993–2016), so replicate b uses the SAME years in all systems. That is what
    allows averaging across systems replicate by replicate and getting the CI of the
    multi-model mean (F6), not just the mean of the individual CIs.
    """
    system, basin, lead, detrend, nboot, seed = job
    cfg = C.load_config()
    bs = MT.bootstrap_fidelity(system, basin, lead, cfg=cfg, detrend=detrend,
                               n_boot=nboot, seed=seed)
    return system, basin, lead, bs          # float64: the CSV percentiles are computed here


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--detrend", action="store_true")
    ap.add_argument("--n-boot", type=int, default=1000)
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--systems", nargs="*", default=None)
    ap.add_argument("--jobs", type=int, default=1,
                    help="parallel processes (compute-bound). IMPORTANT: set BLAS threads "
                         "to 1 or each worker will open as many as there are cores and "
                         "oversubscribe the CPU "
                         "(OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python ...)")
    ap.add_argument("--plot-only", action="store_true",
                    help="redraw the scatters from bootstrap{,_detrend}.csv (no re-bootstrap)")
    args = ap.parse_args()

    cfg = C.load_config()
    nboot = 200 if args.quick else args.n_boot
    suffix = "_detrend" if args.detrend else ""
    mca_dir = C.data_dir("interim", cfg) / "mca"
    out_dir = C.data_dir("interim", cfg) / "metrics"
    out_dir.mkdir(parents=True, exist_ok=True)

    # obs SCF (mode 1) per basin → evaluability; acc_passes from the screening
    scal = list(csv.DictReader(open(mca_dir / f"mca_scalars{suffix}.csv")))
    obs_scf = {r["basin"]: float(r["scf"]) for r in scal
               if r["system"] == "obs" and r["mode"] == "1"}
    acc = {(r["system"], r["basin"], r["lead"]): r
           for r in csv.DictReader(open(C.data_dir("interim", cfg) / "screening"
                                        / f"sst_screening{suffix}.csv"))}

    csv_path = out_dir / f"bootstrap{suffix}.csv"

    if args.plot_only:
        # redraw from the already saved CSV (no re-bootstrap); convert types
        num = {"lead", "evaluable"}
        rows = []
        for r in csv.DictReader(open(csv_path)):
            row = {}
            for k, v in r.items():
                if k in ("system", "basin", "acc_passes"):
                    row[k] = v
                elif k in num:
                    row[k] = int(float(v))
                else:
                    row[k] = float(v)
            rows.append(row)
        print(f"M4 plot-only | detrend={args.detrend} | {len(rows)} cells from {csv_path.name}")
    else:
        systems = args.systems or SC.list_systems(cfg)
        leads = tuple(cfg["forecast"]["analysis_leads"])
        sst_obs = SC.load_obs_sst(cfg); pcp_obs = MT.load_obs_precip(cfg)
        print(f"M4 bootstrap | detrend={args.detrend} | nboot={nboot} | "
              f"{len(systems)}×{len(BASINS)}×{len(leads)} cells")
        jobs = [(sy, b, ld, args.detrend, nboot, args.seed)
                for sy in systems for ld in leads for b in BASINS]
        reps = {}
        if args.jobs > 1:
            from concurrent.futures import ProcessPoolExecutor
            with ProcessPoolExecutor(max_workers=args.jobs) as ex:
                done = 0
                for system, basin, lead, bs in ex.map(_cell_reps, jobs):
                    reps[(system, basin, lead)] = bs
                    done += 1
                    if done % len(BASINS) == 0:
                        print(f"  {done}/{len(jobs)} cells", flush=True)
        else:
            for job in jobs:
                system, basin, lead, bs = _cell_reps(job)
                reps[(system, basin, lead)] = bs
                print(f"  {system:<16} {basin} L{lead} done")

        rows = []
        for system in systems:
            for lead in leads:
                for basin in BASINS:
                    bs = reps[(system, basin, lead)]
                    row = dict(system=system, basin=basin, lead=lead,
                               evaluable=int(obs_scf.get(basin, 1.0) >= SCF_MIN),
                               obs_scf=obs_scf.get(basin, np.nan),
                               acc_passes=acc.get((system, basin, str(lead)), {}).get("passes", ""))
                    for k in ("m1_structure", "m1_response", "acc_index", "r_uv"):
                        lo, md, hi = _pct(bs[k])
                        row[f"{k}_lo"] = lo; row[f"{k}_med"] = md; row[f"{k}_hi"] = hi
                    rows.append(row)
        with open(csv_path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader(); w.writerows(rows)

        # values per replicate (shared year draw) -> CI of multi-model means
        npz = out_dir / f"bootstrap_reps{suffix}.npz"
        # float32 ONLY for storage (half the size); the CSV CIs already came from float64
        np.savez_compressed(npz, n_boot=nboot, seed=args.seed,
                            **{f"{sy}|{b}|{ld}|{k}": v.astype("float32")
                               for (sy, b, ld), bs in reps.items() for k, v in bs.items()})
        print(f"  replicates -> {npz}")

    # --- scatters with CI ---
    figd = C.repo_root() / "figures" / "diagnostic"; figd.mkdir(parents=True, exist_ok=True)
    filt = "detrend (attribution)" if args.detrend else "full signal (primary)"

    def _draw(yk, ylabel, fname, ylim):
        fig, ax = plt.subplots(figsize=(8.5, 6.5))
        for r in rows:
            ev = r["evaluable"] == 1
            x = r["acc_index_med"]; y = r[f"{yk}_med"]
            xerr = [[x - r["acc_index_lo"]], [r["acc_index_hi"] - x]]
            yerr = [[y - r[f"{yk}_lo"]], [r[f"{yk}_hi"] - y]]
            ax.errorbar(x, y, xerr=xerr, yerr=yerr, fmt="none",
                        ecolor=COL[r["basin"]], elinewidth=0.4,
                        alpha=0.35 if ev else 0.12, zorder=1)
            ax.scatter(x, y, c=COL[r["basin"]], marker=MK[r["lead"]], s=45,
                       alpha=0.9 if ev else 0.25,
                       edgecolors="k" if r["acc_passes"] == "True" else "none",
                       linewidths=0.5, zorder=3)
        ax.axhline(0, color="grey", lw=.6); ax.axvline(0, color="grey", lw=.6)
        ax.set_xlim(0, 1); ax.set_ylim(*ylim)
        ax.set_xlabel("ACC of the basin SST index (skill, D-10) — 95% CI")
        ax.set_ylabel(ylabel)
        ax.set_title(f"M3+M4: {ylabel.split('—')[0].strip()} vs skill — {filt}", fontsize=11)
        leg = ([Line2D([], [], marker="o", color=COL[b], ls="", label=b) for b in BASINS] +
               [Line2D([], [], marker=MK[l], color="0.4", ls="", label=f"lead {l}") for l in (1, 2, 3)] +
               [Line2D([], [], marker="o", mfc="0.6", mec="k", ls="", label="passes gate"),
                Line2D([], [], marker="o", mfc="0.7", mec="none", alpha=0.25, ls="",
                       label=f"not evaluable (SCF_obs<{SCF_MIN})")])
        ax.legend(handles=leg, fontsize=8, ncol=2, loc="lower right")
        fig.savefig(figd / fname, dpi=130, bbox_inches="tight")

    # common Y range [-1,1] in the 4 figures (structure and response) for visual comparison
    _draw("m1_structure", "STRUCTURE fidelity @WAfr (M1, primary) — 95% CI",
          f"scatter_M4_structure{suffix}.png", (-1, 1))
    _draw("m1_response", "RESPONSE fidelity @Sahel (M1, complementary) — 95% CI",
          f"scatter_M4_response{suffix}.png", (-1, 1))

    print(f"OK: {len(rows)} cells → {csv_path}")
    print(f"  scatter structure -> {figd / f'scatter_M4_structure{suffix}.png'}")
    print(f"  scatter response  -> {figd / f'scatter_M4_response{suffix}.png'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
