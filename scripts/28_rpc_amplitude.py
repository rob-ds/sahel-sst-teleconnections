#!/usr/bin/env python
"""F? (D-19 / amplitude) — is the low amplitude (σ-ratio<1), e.g. in MED, UNDERCONFIDENCE (signal-
to-noise paradox) rather than a fidelity failure? → Ratio of Predictable Components (RPC).

Eade et al. 2014 / Scaife & Smith 2018. Per (system, basin, lead), with the PER-MEMBER basin SST
indices (processed/c3s/<sys>_sst_idx_members.nc):
    σ_em   = std_year(ensemble mean)
    σ_mem  = sqrt(mean_m var_year(member))             # total variance of a member (signal+noise)
    PC     = σ_em / σ_mem                              # predictable component of the MODEL
    ACC    = corr(ensemble mean, obs)
    σ-ratio= σ_em / σ_obs                              # Taylor amplitude
    RPC    = ACC / PC                                  # >1 ⇒ underconfident; <1 ⇒ overconfident
σ_em overestimates the signal due to the finite ensemble (var_em = σ_s² + σ_e²/N) ⇒ PC biased high
⇒ RPC CONSERVATIVE (if RPC>1 with this, corrected it is even larger). CI by year bootstrap (n=1000,
seed 0): per cell (own years) and basin median (SHARED resampling over the common period).
Obs SST index recomputed as in the Taylor.

Usage:  conda run -n sahelsst python scripts/28_rpc_amplitude.py
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import xarray as xr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from sahelsst import config as C
from sahelsst.plotting import maps as MP
from sahelsst import systems as SY
from sahelsst.analysis import screening as SC
from sahelsst.preprocess import pipeline as P

BASINS = ("PAC", "ATL", "MED")
REGION = {"PAC": "ETPAC", "ATL": "ETATL", "MED": "MED"}
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}
BMK = {"PAC": "o", "ATL": "s", "MED": "^"}
LSZ = {1: 130, 2: 80, 3: 45}
LEADS = (1, 2, 3)
NBOOT = 1000


def _obs_idx(cfg, basin):
    spec = SC.basin_spec(cfg, basin)
    o = SC.crop_basin(SC.load_obs_sst(cfg), spec)
    return P.region_mean(o, spec["box"], spec.get("excludes"))


def _plet(ax, letter):
    """Panel letter (standard format): white box in the upper-left corner."""
    ax.text(0.025, 0.975, f"({letter})", transform=ax.transAxes, va="top", ha="left",
            fontsize=13, fontweight="bold", zorder=10,
            bbox=dict(boxstyle="square,pad=0.25", fc="white", ec="0.4", lw=0.6))


def _dump(path, rows):
    """CSV dump of a list of dicts; floats written with full precision."""
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        for r in rows:
            w.writerow({k: repr(float(v)) if isinstance(v, (float, np.floating)) else v
                        for k, v in r.items()})
    print(f"OK -> {path}")


def _span(values, pad=0.05):
    """Axis limits covering every value, padded and rounded outwards to 0.1."""
    v = [x for x in values if np.isfinite(x)]
    return float(np.floor((min(v) - pad) * 10) / 10), float(np.ceil((max(v) + pad) * 10) / 10)


def _cell_label(cell):
    """'eccc_cansipsv2 MED L1' -> 'ECCC CanSIPSv2 MED L1' (Table 1 name)."""
    system, *rest = cell.split(" ")
    return " ".join([SY.display_name(system)] + rest)


def _rpc(xm, ov):
    """RPC, ACC, PC, σ-ratio of a block (member, year) vs obs (year).

    Includes the finite-ensemble-corrected version of PC/RPC: var(ensemble mean) =
    σ_sig² + σ_noise²/N overestimates the signal → σ_sig² is debiased by subtracting σ_noise²/N
    (σ_noise² = intra-ensemble variance averaged over years). PC_corr ≤ PC ⇒ RPC_corr ≥ RPC
    (conservative correction).

    N is the number of members that CARRY DATA, not the size of the `member` dimension. The
    CDS pads that dimension to the largest ensemble a system has at any start month and fills
    the rest with NaN (CFSv2 is served with 24 usable members at some start months and 28 at
    others), so the dimension size would overstate N and under-correct σ_sig². Every reduction
    here is nan-aware and therefore already averages over exactly the populated members; this
    count is the same set, which keeps N consistent with the σ_em and the noise it divides.
    Returned as `nmem` so the caller records what was used.
    """
    present = np.isfinite(xm).any(axis=1)                       # members with any finite year
    nmem = int(present.sum())
    if nmem < 2:
        raise ValueError(f"finite-ensemble correction needs >=2 members carrying data, got "
                         f"{nmem} of a {xm.shape[0]}-member dimension")
    em = np.nanmean(xm, axis=0)
    s_em = np.nanstd(em, ddof=1)
    s_mem = np.sqrt(np.nanmean(np.nanvar(xm, axis=1, ddof=1)))
    s_obs = np.nanstd(ov, ddof=1)
    if not (s_em > 0 and s_mem > 0 and s_obs > 0):
        return None
    acc = float(np.corrcoef(em, ov)[0, 1])
    pc = s_em / s_mem
    noise = float(np.nanmean(np.nanvar(xm, axis=0, ddof=1)))    # intra-ens. var, mean in years
    sig2c = max(s_em ** 2 - noise / nmem, 0.0)
    pc_corr = np.sqrt(sig2c) / s_mem
    rpc_corr = acc / pc_corr if pc_corr > 0 else float("nan")
    return dict(nmem=nmem, acc=acc, pc=pc, rpc=acc / pc, sigma_ratio=s_em / s_obs,
                pc_corr=pc_corr, rpc_corr=rpc_corr)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--supp", action="store_true",
                    help="supplementary figure S16: ACC/PC decomposition + ensemble-corrected RPC")
    MP.add_output_args(ap, 600)
    args = ap.parse_args()
    cfg = C.load_config()
    proc = C.data_dir("processed", cfg)
    systems = SC.list_systems(cfg)
    obs = {b: _obs_idx(cfg, b) for b in BASINS}

    rec = []; blocks = {b: [] for b in BASINS}   # blocks: (xm, ov) per basin for common bootstrap
    for s in systems:
        # NorCPM1 lives in its own processed/ subdirectory, as in the other loaders
        p = proc / ("norcpm1" if s == "norcpm1" else "c3s") / f"{s}_sst_idx_members.nc"
        if not p.exists():
            print(f"  [warning] {s}: member-index file not found, system skipped ({p})")
            continue
        da = xr.open_dataset(p)["sst_index"]
        for b in BASINS:
            if REGION[b] not in da["region"].values:
                continue
            for ld in LEADS:
                # explicit (member, year): NorCPM1 stores (year, member), C3S (member, year)
                x = da.sel(region=REGION[b], lead=ld).transpose("member", "year")
                o = obs[b]
                yrs = np.intersect1d(x["year"].values, o["year"].values)
                if len(yrs) < 8:
                    continue
                xm = x.sel(year=yrs).values; ov = o.sel(year=yrs).values
                pt = _rpc(xm, ov)
                if pt is None:
                    continue
                # per-cell CI (bootstrap of own years)
                rng = np.random.default_rng(0); nyr = len(yrs); boot = []
                for _ in range(NBOOT):
                    idx = rng.integers(0, nyr, nyr)
                    r = _rpc(xm[:, idx], ov[idx])
                    if r:
                        boot.append(r["rpc"])
                lo, hi = np.nanpercentile(boot, [2.5, 97.5])
                nmem = pt.pop("nmem")        # members that carried data, as `_rpc` counted them
                rec.append(dict(system=s, basin=b, lead=ld, N=nmem, **pt,
                                rpc_lo=lo, rpc_hi=hi))
                blocks[b].append((xm, ov, yrs))

    out = C.data_dir("interim", cfg) / "metrics" / "rpc_amplitude.csv"
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["system", "basin", "lead", "N", "acc", "pc", "rpc",
                                           "sigma_ratio", "pc_corr", "rpc_corr", "rpc_lo", "rpc_hi"])
        w.writeheader(); w.writerows(rec)
    print(f"-> {out}   (n={len(rec)})\n")

    # CI of the basin MEDIAN with SHARED year resampling (common 24-year period),
    # on BOTH axes: RPC (calibration) and σ-ratio (amplitude) → 2-D cross in the figure
    bstat = {}
    for b in BASINS + ("POOLED",):
        pool = [c for bb in BASINS for c in blocks[bb]] if b == "POOLED" else blocks[b]
        cells = [(xm, ov) for xm, ov, yrs in pool if len(yrs) == 24]
        rng = np.random.default_rng(0); meds = []; smeds = []
        for _ in range(NBOOT):
            idx = rng.integers(0, 24, 24)
            vals = [_rpc(xm[:, idx], ov[idx]) for xm, ov in cells]
            vals = [v for v in vals if v]
            if vals:
                meds.append(np.median([v["rpc"] for v in vals]))
                smeds.append(np.median([v["sigma_ratio"] for v in vals]))
        bstat[b] = (np.percentile(meds, 2.5), np.percentile(meds, 97.5),
                    np.percentile(smeds, 2.5), np.percentile(smeds, 97.5))

    print(f"{'basin':7s} {'n':>3s} {'ACC':>6s} {'σ-ratio':>8s} {'PC':>6s} {'RPC':>6s} "
          f"{'med RPC 95% CI':>16s}  {'RPC>1*':>7s} {'RPC<1*':>7s}")
    med = lambda sub, k: np.median([r[k] for r in sub])  # noqa: E731
    for b in BASINS + ("POOLED",):
        sub = rec if b == "POOLED" else [r for r in rec if r["basin"] == b]
        if not sub:
            continue
        ci = bstat.get(b, (float("nan"),) * 4)
        nuc = sum(1 for r in sub if r["rpc_lo"] > 1)     # robustly underconfident
        noc = sum(1 for r in sub if r["rpc_hi"] < 1)     # robustly overconfident
        print(f"{b:7s} {len(sub):3d} {med(sub,'acc'):+6.2f} {med(sub,'sigma_ratio'):8.2f} "
              f"{med(sub,'pc'):6.2f} {med(sub,'rpc'):6.2f}  [{ci[0]:+.2f},{ci[1]:+.2f}]  "
              f"{nuc:3d}/{len(sub):<2d}  {noc:3d}/{len(sub):<2d}")
    print("\n* whole per-cell CI95 >1 (under) or <1 (over).  Reading: ATL ROBUSTLY overconfident "
          "(amplitude OK, unverified signal = fidelity failure); MED RPC≈1 with low σ-ratio "
          "(calibratable amplitude, real but damped teleconnection); PAC calibrated.")

    # ---- dumps (source of the numbers in the text); refreshed by both the main and the --supp run ----
    mdir = C.data_dir("interim", cfg) / "metrics"
    cell = lambda r: f"{r['system']} {r['basin']} L{r['lead']}"  # noqa: E731
    f8 = []
    for b in BASINS + ("POOLED",):
        sub = rec if b == "POOLED" else [r for r in rec if r["basin"] == b]
        if not sub:
            continue
        rlo, rhi, slo, shi = bstat.get(b, (float("nan"),) * 4)
        row = dict(basin=b, n=len(sub), n_systems=len({r["system"] for r in sub}),
                   median_acc=med(sub, "acc"), median_pc=med(sub, "pc"), median_rpc=med(sub, "rpc"),
                   median_sigma_ratio=med(sub, "sigma_ratio"),
                   rpc_median_ci_lo=rlo, rpc_median_ci_hi=rhi,
                   sigma_median_ci_lo=slo, sigma_median_ci_hi=shi,
                   n_rpc_lo_gt_1=int(sum(r["rpc_lo"] > 1 for r in sub)),     # robustly underconfident
                   n_rpc_hi_lt_1=int(sum(r["rpc_hi"] < 1 for r in sub)),     # robustly overconfident
                   n_sigma_lt_0p8=int(sum(r["sigma_ratio"] < 0.8 for r in sub)),
                   n_sigma_gt_1p2=int(sum(r["sigma_ratio"] > 1.2 for r in sub)))
        for k, short in (("sigma_ratio", "sigma"), ("rpc", "rpc")):
            lo_r, hi_r = min(sub, key=lambda r: r[k]), max(sub, key=lambda r: r[k])
            row.update({f"{short}_min": lo_r[k], f"{short}_min_cell": cell(lo_r),
                        f"{short}_max": hi_r[k], f"{short}_max_cell": cell(hi_r)})
        f8.append(row)
    _dump(mdir / "fig8_stats.csv", f8)

    s17 = []
    for b in BASINS + ("POOLED",):
        sub = [r for r in rec if (b == "POOLED" or r["basin"] == b) and np.isfinite(r["rpc_corr"])]
        if not sub:
            continue
        big = max(sub, key=lambda r: abs(r["rpc_corr"] - r["rpc"]))
        cross = [r for r in sub if (r["rpc"] > 1) != (r["rpc_corr"] > 1)]
        s17.append(dict(basin=b, n=len(sub), median_rpc=med(sub, "rpc"),
                        median_rpc_corr=med(sub, "rpc_corr"),
                        median_shift=med(sub, "rpc_corr") - med(sub, "rpc"),
                        max_abs_diff=abs(big["rpc_corr"] - big["rpc"]), max_abs_diff_cell=cell(big),
                        n_cells_cross_rpc1=len(cross),
                        n_cells_cross_rpc1_robust=int(sum((r["rpc_lo"] > 1) or (r["rpc_hi"] < 1)
                                                          for r in cross)),
                        cells_cross_rpc1="; ".join(cell(r) for r in cross),
                        cells_cross_rpc1_ci="; ".join(f"[{r['rpc_lo']:.2f}, {r['rpc_hi']:.2f}]"
                                                      for r in cross)))
    _dump(mdir / "figS17_stats.csv", s17)

    # ---- S16 (supplementary to F9): ACC/PC decomposition + finite-ensemble-corrected RPC ----
    if args.supp:
        med2 = lambda sub, k: np.median([r[k] for r in sub])  # noqa: E731
        fig, (axA, axB) = plt.subplots(1, 2, figsize=(13.6, 6.4))
        # --- panel (a): ACC vs PC; the diagonal ACC=PC is RPC=1 (breaks down the why of each
        # regime)
        axA.grid(True, color="0.88", lw=0.6); axA.set_axisbelow(True)
        axA.plot([0, 1.05], [0, 1.05], ls="--", color="0.5", lw=1.1, zorder=1)
        for r in rec:
            c = COL[r["basin"]]
            rob = (r["rpc_lo"] > 1) or (r["rpc_hi"] < 1)
            axA.scatter(r["pc"], r["acc"], marker=BMK[r["basin"]], s=LSZ[r["lead"]],
                        facecolor=c if rob else "none", edgecolors="0.25" if rob else c,
                        linewidths=0.7 if rob else 1.6, alpha=0.9, zorder=2)
        for b in BASINS:
            sub = [r for r in rec if r["basin"] == b]
            axA.scatter(med2(sub, "pc"), med2(sub, "acc"), marker=BMK[b], s=340, facecolor=COL[b],
                        edgecolors="0.25", linewidths=1.3, alpha=0.65, zorder=5)
        # above the diagonal: ACC>PC → RPC>1 (underconfident); below: ACC<PC → RPC<1 (overconfident)
        axA.text(0.05, 0.80, "ACC > PC\n→ RPC > 1 (underconfident)", transform=axA.transAxes,
                 ha="left", va="top", fontsize=8.5, color="0.35", style="italic")
        axA.text(0.30, 0.06, "ACC < PC\n→ RPC < 1 (overconfident)", transform=axA.transAxes,
                 ha="left", va="bottom", fontsize=8.5, color="0.35", style="italic")
        axA.set_xlabel("predictable component  PC = σ(ens. mean) / σ(member)", fontsize=12)
        axA.set_ylabel("skill  ACC (ensemble mean, obs)", fontsize=12)
        axA.set_xlim(0, 1.05); axA.set_ylim(0, 1.05)   # same cap → 1:1 ends at top right
        axA.tick_params(labelsize=11); _plet(axA, "a")
        # --- panel (b): RPC raw vs finite-ensemble-corrected (defence: the correction is
        # negligible)
        axB.grid(True, color="0.88", lw=0.6); axB.set_axisbelow(True)
        axB.axhline(1, color="0.5", lw=1.0, ls=":", zorder=1)
        axB.axvline(1, color="0.5", lw=1.0, ls=":", zorder=1)
        blo, bhi = _span([r[k] for r in rec for k in ("rpc", "rpc_corr")])   # every cell drawn
        axB.plot([blo, bhi], [blo, bhi], ls="--", color="0.5", lw=1.1, zorder=1)
        for r in rec:
            c = COL[r["basin"]]
            axB.scatter(r["rpc"], r["rpc_corr"], marker=BMK[r["basin"]], s=LSZ[r["lead"]],
                        facecolor=c, edgecolors="none", alpha=0.5, zorder=2)
        for b in BASINS:
            sub = [r for r in rec if r["basin"] == b]
            axB.scatter(med2(sub, "rpc"), med2(sub, "rpc_corr"), marker=BMK[b], s=340,
                        facecolor=COL[b], edgecolors="0.25", linewidths=1.3, alpha=0.65, zorder=5)
        # annotation built from figS17_stats.csv written above (no hard-coded numbers)
        st = {r["basin"]: r for r in csv.DictReader(open(mdir / "figS17_stats.csv"))}
        pool = st["POOLED"]
        shift = max(abs(float(st[b]["median_shift"])) for b in BASINS if b in st)
        lines = ["ensemble-size correction (RPC_corr − RPC):",
                 f"basin medians move ≤ {shift:.2f}",
                 f"largest cell change {float(pool['max_abs_diff']):.2f} "
                 f"({_cell_label(pool['max_abs_diff_cell'])})"]
        ncross, nrob = int(pool["n_cells_cross_rpc1"]), int(pool["n_cells_cross_rpc1_robust"])
        if ncross == 0:
            lines.append("no cell crosses RPC = 1")
        else:
            cells = ", ".join(_cell_label(c) for c in pool["cells_cross_rpc1"].split("; "))
            lines.append(f"{ncross} cell{' crosses' if ncross == 1 else 's cross'} RPC = 1: {cells}")
            rob = "robust" if nrob == ncross else ("not robust" if nrob == 0 else f"{nrob} robust")
            lines.append(f"({rob}; RPC 95% CI {pool['cells_cross_rpc1_ci']})")
        print("  S16(b) annotation:", " | ".join(lines))
        # short lines keep the block in the empty lower-right half-plane (all points lie on the 1:1);
        # the white box only hides grid lines there, never a point
        axB.text(0.97, 0.04, "\n".join(lines), transform=axB.transAxes, ha="right", va="bottom",
                 fontsize=8.5, color="0.2", zorder=6,
                 bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="0.7", lw=0.6, alpha=0.92))
        axB.set_xlabel("RPC (raw)", fontsize=12)
        axB.set_ylabel("RPC (ensemble-size corrected)", fontsize=12)
        axB.set_xlim(blo, bhi); axB.set_ylim(blo, bhi)
        axB.tick_params(labelsize=11); _plet(axB, "b")
        leg = ([Line2D([], [], marker=BMK[b], color=COL[b], ls="", ms=9, label=b) for b in BASINS] +
               [Line2D([], [], marker="o", color="0.5", ls="", ms=np.sqrt(LSZ[l]) * 0.7,
                       label=f"lead {l}") for l in LEADS] +
               [Line2D([], [], marker="o", color="0.2", mfc="0.6", ls="", ms=11,
                       label="basin median"),
                Line2D([], [], color="0.5", ls="--", label="1:1  (a: RPC = 1)")])
        fig.legend(handles=leg, loc="lower center", ncol=len(leg), fontsize=9,
                   bbox_to_anchor=(0.5, -0.02), frameon=False, handletextpad=0.5, columnspacing=1.4)
        fig.subplots_adjust(bottom=0.16, wspace=0.22)
        fout = MP.figure_dir(args) / "figS16_rpc_decomp.png"
        fout.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(fout, dpi=args.dpi, bbox_inches="tight")
        print(f"OK -> {fout}")
        return 0

    # ---- figure: σ-ratio (amplitude) vs RPC (calibration) with the three regimes ----
    fig = plt.figure(figsize=(13.5, 7.2))
    gs = fig.add_gridspec(2, 2, width_ratios=[7, 1], height_ratios=[1, 7],
                          wspace=0.015, hspace=0.015)
    ax = fig.add_subplot(gs[1, 0])
    axtop = fig.add_subplot(gs[0, 0], sharex=ax)
    axright = fig.add_subplot(gs[1, 1], sharey=ax)
    ax.grid(True, color="0.88", lw=0.6); ax.set_axisbelow(True)     # grey vertical+horizontal grid
    ax.axhline(1, color="0.5", lw=1.0, ls="--", zorder=1)
    ax.axvline(1, color="0.5", lw=1.0, ls=":", zorder=1)
    ax.axvspan(0.0, 0.8, color="#9c3324", alpha=0.05, zorder=0)     # amplitude deficit
    for r in rec:                                    # spread in F7 style: fill=robust / open
        c = COL[r["basin"]]
        rob = (r["rpc_lo"] > 1) or (r["rpc_hi"] < 1)   # RPC CI95 excludes 1 (robust over/under)
        ax.scatter(r["sigma_ratio"], r["rpc"], marker=BMK[r["basin"]], s=LSZ[r["lead"]],
                   facecolor=c if rob else "none",
                   edgecolors="0.25" if rob else c,
                   linewidths=0.7 if rob else 1.6, alpha=0.9, zorder=2)
    for b in BASINS:                                 # basin median
        sub = [r for r in rec if r["basin"] == b]
        mx, my = med(sub, "sigma_ratio"), med(sub, "rpc")
        rlo, rhi, slo, shi = bstat[b]                # 2-D CI95 cross + F7-style median marker
        ax.errorbar(mx, my, yerr=[[my - rlo], [rhi - my]], xerr=[[mx - slo], [shi - mx]],
                    fmt="none", ecolor="0.2", elinewidth=1.4, capsize=4, zorder=4)
        # opaque white base: hides the whisker stretch falling inside the median polygon
        ax.scatter(mx, my, marker=BMK[b], s=340, color="white", edgecolors="none", zorder=4.6)
        ax.scatter(mx, my, marker=BMK[b], s=340, facecolor=COL[b], edgecolors="0.25",
                   linewidths=1.3, alpha=0.65, zorder=5)
    # regime interpretation (MED calibratable / ATL overconfident / PAC calibrated) and the
    # conventional
    # band threshold σ-ratio<0.8 → to the caption / main text, not embedded in the figure
    ax.set_xlabel("amplitude  σ-ratio  =  σ(ensemble mean) / σ(obs)", fontsize=13)
    ax.set_ylabel("RPC  =  ACC / predictable component\n(>1 underconfident,  <1 overconfident)",
                  fontsize=13)
    ax.tick_params(labelsize=12)
    ax.set_xlim(left=0.0)                            # no white gap below σ-ratio=0
    ylim = _span([r["rpc"] for r in rec] + [bstat[b][k] for b in BASINS for k in (0, 1)])
    ax.set_ylim(*ylim)                               # every cell drawn; right box plot shares this axis
    print(f"  F9 RPC axis: {ylim}")

    # marginal box plots per basin: box=IQR, whiskers 5–95 (sample spread, complements the cross)
    def _box(axm, data, vert):
        bp = axm.boxplot(data, vert=vert, positions=range(len(BASINS)), widths=0.55,
                         patch_artist=True, showfliers=False, whis=(5, 95),
                         medianprops=dict(color="0.15", lw=1.4))
        for k, b in enumerate(BASINS):
            bp["boxes"][k].set(facecolor=COL[b], alpha=0.55, edgecolor=COL[b])
            bp["whiskers"][2 * k].set_color(COL[b]); bp["whiskers"][2 * k + 1].set_color(COL[b])
            bp["caps"][2 * k].set_color(COL[b]); bp["caps"][2 * k + 1].set_color(COL[b])
    _box(axtop, [[r["sigma_ratio"] for r in rec if r["basin"] == b] for b in BASINS], False)
    _box(axright, [[r["rpc"] for r in rec if r["basin"] == b] for b in BASINS], True)
    axtop.set_ylim(-0.6, len(BASINS) - 0.4); axtop.set_yticks([])
    axright.set_xlim(-0.6, len(BASINS) - 0.4); axright.set_xticks([])
    plt.setp(axtop.get_xticklabels(), visible=False)
    plt.setp(axright.get_yticklabels(), visible=False)
    # fully clean marginal axes (no double axis redundant with the panel)
    for sp in axtop.spines.values():
        sp.set_visible(False)
    for sp in axright.spines.values():
        sp.set_visible(False)
    axtop.tick_params(left=False, bottom=False); axright.tick_params(left=False, bottom=False)

    # SHARED legend outside, one row below the panel (no frame), as F7/F8
    leg = ([Line2D([], [], marker=BMK[b], color=COL[b], ls="", ms=9, label=b) for b in BASINS] +
           [Line2D([], [], marker="o", color="0.5", ls="", ms=np.sqrt(LSZ[l]) * 0.7,
                   label=f"lead {l}") for l in LEADS] +
           [Line2D([], [], marker="o", mfc="0.35", mec="0.25", mew=0.7, ls="", ms=10,
                   label="filled: RPC CI ∌ 1 (robust)"),
            Line2D([], [], marker="o", mfc="none", mec="0.35", mew=1.8, ls="", ms=10,
                   label="open: RPC CI crosses 1"),
            Line2D([], [], marker="o", color="0.2", mfc="0.6", ls="", ms=12,
                   label="basin median ± 95% CI (2-D)"),
            Line2D([], [], color="0.5", ls="--", label="RPC = 1 (calibrated)"),
            Line2D([], [], color="0.5", ls=":", label="σ-ratio = 1 (full amplitude)")])
    fig.legend(handles=leg, loc="lower center", ncol=6, fontsize=9,
               bbox_to_anchor=(0.5, -0.07), frameon=False, handletextpad=0.5, columnspacing=1.4)
    # no embedded title: that text opens the figure caption in the manuscript
    fout = MP.figure_dir(args) / "fig9_rpc_amplitude.png"
    fout.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(fout, dpi=args.dpi, bbox_inches="tight")
    print(f"OK -> {fout}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
