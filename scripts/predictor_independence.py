#!/usr/bin/env python
"""How independent are the three SST predictors? Correlations between the observed mode-1 U.

Pairwise correlation of the observed expansion coefficients of the three basins (OISST and GPCC,
JAS 1993-2016), for U and for Z, each in three forms:
    full               the primary MCA (`mca_expansion.nc`)
    detrended_branch   the MCA run on linearly detrended fields (`mca_expansion_detrend.nc`)
    detrended_series   the primary coefficient with its own linear trend removed
Two p-values account for autocorrelation, both two-sided:
    p_neff   t-test on the effective sample size of Bretherton et al. (1999), the manuscript's
             `sst_skill.effective_n_corr`, n_eff = n (1 - r1x r1y) / (1 + r1x r1y) clipped to [3, n]
    p_phase  Ebisuzaki (1997) phase-randomised surrogates of the first series of the pair
             (`core.surrogates`, 10000 surrogates, seed 0)
They are per pair, with no correction for the three pairs tested.

Output: data/interim/metrics/predictor_independence.csv

Usage:
    python scripts/predictor_independence.py
"""
from __future__ import annotations

import argparse
import csv
import itertools
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import xarray as xr
from scipy import stats

from sahelsst import config as C
from sahelsst.analysis.sst_skill import effective_n_corr
from sahelsst.core.stats import lag1_autocorr
from sahelsst.core.surrogates import phase_randomize

BASINS = ("PAC", "ATL", "MED")
N_SURROGATES, SEED = 10000, 0


def _detrend(x, t):
    return x - np.polyval(np.polyfit(t, x, 1), t)


def _pair_stats(x, y, rng):
    r = float(np.corrcoef(x, y)[0, 1])
    n_eff = float(effective_n_corr(x[:, None], y[:, None])[0])
    df = max(n_eff - 2.0, 1.0)
    p_neff = float(2 * stats.t.sf(abs(r) * np.sqrt(df / (1 - r ** 2)), df))
    sur = phase_randomize(x, N_SURROGATES, rng=rng)
    yc = y - y.mean()
    sc = sur - sur.mean(axis=1, keepdims=True)
    rs = (sc @ yc) / np.sqrt((sc ** 2).sum(axis=1) * (yc @ yc))
    p_phase = float((np.abs(rs) >= abs(r)).mean())
    return dict(r=r, r1_a=lag1_autocorr(x), r1_b=lag1_autocorr(y), n=len(x), n_eff=n_eff,
                p_neff=p_neff, p_phase=p_phase)


def build_rows(cfg) -> list[dict]:
    """One row per coefficient x form x pair; writes nothing."""
    mdir = C.data_dir("interim", cfg) / "mca"
    full = xr.open_dataset(mdir / "mca_expansion.nc")
    dtr = xr.open_dataset(mdir / "mca_expansion_detrend.nc")
    years = full["year"].values.astype(float)
    rng = np.random.default_rng(SEED)

    rows = []
    for var, label in (("u", "U"), ("v", "Z")):
        series = {
            "full": {b: full[var].sel(cell=f"obs_{b}").values for b in BASINS},
            "detrended_branch": {b: dtr[var].sel(cell=f"obs_{b}").values for b in BASINS},
        }
        series["detrended_series"] = {b: _detrend(v, years) for b, v in series["full"].items()}
        for form, sr in series.items():
            for a, b in itertools.combinations(BASINS, 2):
                rows.append(dict(coefficient=label, form=form, pair=f"{a}-{b}",
                                 **_pair_stats(sr[a], sr[b], rng)))
    return rows


def main() -> int:
    argparse.ArgumentParser(description=__doc__,
                            formatter_class=argparse.RawDescriptionHelpFormatter).parse_args()
    cfg = C.load_config()
    rows = build_rows(cfg)
    out = C.data_dir("interim", cfg) / "metrics" / "predictor_independence.csv"
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        for r in rows:
            w.writerow({k: repr(v) if isinstance(v, float) else v for k, v in r.items()})
    print(f"OK -> {out}  ({len(rows)} rows)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
