#!/usr/bin/env python
"""F6 (manuscript) — beacon trajectories: drift of each system with lead in skill×footprint plane.

Per basin (panel), each system is a trajectory joining its leads 1→2→3 (arrow towards lead 3)
in (X=SST ACC skill, Y=footprint STRUCTURE fidelity). The line is coloured by the system's mean
MECHANISM fidelity → shows at once: how it degrades with lead (drift), which basin, and
whether the mechanism goes along.

PRIMARY = full signal; `--detrend` = supplement.

Usage:
    python scripts/10_trajectories.py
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

plt.rcParams["hatch.linewidth"] = 0.6       # thin diagonals (ACC gate)
plt.rcParams["axes.linewidth"] = 0.6        # thin panel frames

from sahelsst import config as C
from sahelsst.plotting import maps as MP
from sahelsst import systems as SY
from sahelsst.analysis import mechanism as ME

BASINS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}
BMK = {"PAC": "o", "ATL": "s", "MED": "^"}        # marker = basin (consistent with F7)
# Spectral_r: diverging WITHOUT white (blue=−, green-yellow≈0, red=+) → everything coloured
MECH_CMAP = "Spectral_r"; MECH_VMIN, MECH_VMAX = -1.0, 1.0
# mechanism metric to show: combined (headline) or each signature separately (supplementary)
MKEY = {"combined": "mean", "min": "min", "large": "large", "local": "local"}
MLABEL = {"combined": "MECHANISM fidelity (mean large-scale + local)",
          "min": "MECHANISM fidelity (min large-scale/local)",
          "large": "large-scale mechanism fidelity (congruence)",
          "local": "local mechanism fidelity (congruence)"}
# GLOBAL size convention: larger = less lag (lead 1 largest, shrinks with lag)
SZ = {1: 130, 2: 80, 3: 40}          # cloud (individual points, opaque)
MSZ = {1: 340, 2: 240, 3: 150}       # multi-model mean diamond (with transparency)


def _read(path):
    return list(csv.DictReader(open(path)))


def _plet(ax, letter, *, inside=True):
    """Panel letter (a)-(f). inside=True → white box inside (scatter); False → above (matrix)."""
    if inside:
        ax.text(0.025, 0.975, f"({letter})", transform=ax.transAxes, va="top", ha="left",
                fontsize=13, fontweight="bold", zorder=10,
                bbox=dict(boxstyle="square,pad=0.25", fc="white", ec="0.4", lw=0.6))
    else:
        ax.text(0.0, 1.012, f"({letter})", transform=ax.transAxes, va="bottom", ha="left",
                fontsize=13, fontweight="bold")


def _robust_set(mdir, suffix, metric):
    """Robust cells for the displayed metric, by the single rule `ME.is_robust` (CI lo > 0).

    combined(mean)/min -> COMBINED bootstrap (shared resampling, the metric's own CI);
    large/local -> per-signature bootstrap. Returns None (no marking) if the CSV is missing.
    """
    if metric in ("combined", "min"):
        p = mdir / f"mechanism_boot_combined{suffix}.csv"
        if not p.exists():
            print("  [warning] mechanism_boot_combined missing → no robustness mark")
            return None
        lo = "mean_lo" if metric == "combined" else "min_lo"
        return {(r["system"], r["basin"], int(r["lead"])) for r in _read(p) if ME.is_robust(r[lo])}
    p = mdir / f"mechanism_boot{'' if metric == 'large' else '_local'}{suffix}.csv"
    if not p.exists():
        print("  [warning] per-signature bootstrap missing → no robustness mark")
        return None
    return {(r["system"], r["basin"], int(r["lead"]))
            for r in _read(p) if ME.is_robust(r["mech_congruence_lo"])}


def _robust_source(mdir, suffix, metric):
    """(file name, all cells) of the bootstrap table `_robust_set` reads, or None if absent."""
    name = (f"mechanism_boot_combined{suffix}.csv" if metric in ("combined", "min") else
            f"mechanism_boot{'' if metric == 'large' else '_local'}{suffix}.csv")
    p = mdir / name
    return (name, [(r["system"], r["basin"], r["lead"]) for r in _read(p)]) if p.exists() else None


def _scatter(ax, basin, traj, cmap, norm, *, ylabel=False, legend=False,
             robust=None, mark="desat", mmic=None):
    """Cloud (all models×leads, size=lead) + arrow of the multi-model mean L1→L3.

    With mark='desat' the NON-robust cells (mechanism CI crosses 0) are greyed; only the
    robust ones keep the mechanism colour → robustness dominates visually."""
    from matplotlib.lines import Line2D
    desat = (robust is not None and mark == "desat")
    for (b, sys_), pts in traj.items():
        if b != basin:
            continue
        for (ld, x, y, mc, _s) in pts:
            is_rob = (not desat) or ((sys_, basin, ld) in robust)
            if is_rob:
                ax.scatter(x, y, s=SZ[ld], c=[mc], cmap=cmap, norm=norm, marker=BMK[basin],
                           alpha=0.95, edgecolors="0.2", linewidths=0.7, zorder=3)
            else:                                # not robust → hollow, coloured outline
                ax.scatter(x, y, s=SZ[ld], marker=BMK[basin], facecolors="none",
                           edgecolors=[cmap(norm(mc))], linewidths=2.2, alpha=0.95, zorder=2)
    mean = []
    for ld in (1, 2, 3):
        cs = [p for (b, _), v in traj.items() if b == basin for p in v if p[0] == ld]
        if not cs:
            continue
        ic = mmic.get((basin, ld)) if mmic else None     # 95% CI of the multi-model MEAN
        mean.append((ld, np.mean([c[1] for c in cs]), np.mean([c[2] for c in cs]),
                     np.mean([c[3] for c in cs]), ic))
    mx = [m[1] for m in mean]; my = [m[2] for m in mean]
    ax.plot(mx, my, "-", color="0.2", lw=2.4, alpha=0.6, zorder=4, solid_capstyle="round")
    if len(mean) >= 2:
        ax.annotate("", xy=(mx[-1], my[-1]), xytext=(mx[-2], my[-2]),
                    arrowprops=dict(arrowstyle="-|>", color="0.2", lw=2.4, alpha=0.6,
                                    mutation_scale=20), zorder=4)
    for (ld, x, y, mc, ic) in mean:
        if ic is not None:        # 95% CI of the multi-model MEAN (paired year bootstrap)
            ax.errorbar(x, y, xerr=[[max(0, x - ic[0])], [max(0, ic[1] - x)]],
                        yerr=[[max(0, y - ic[2])], [max(0, ic[3] - y)]], fmt="none",
                        ecolor="0.25", elinewidth=1.0, capsize=2.5, alpha=0.75, zorder=6)
        ax.scatter(x, y, s=MSZ[ld], c=[mc], cmap=cmap, norm=norm, marker=BMK[basin], alpha=0.5,
                   edgecolors="k", linewidths=1.6, zorder=7)
        ax.annotate(f"L{ld}", (x, y), fontsize=11.5, fontweight="bold",
                    xytext=(7, 7), textcoords="offset points", zorder=8)
    ax.set_axisbelow(True)
    ax.grid(True, color="0.85", lw=0.6, zorder=0)         # grey grid H+V
    ax.axhline(0, color="0.55", lw=0.8, zorder=0.5)       # null structure reference
    ax.set_xlim(0, 1); ax.set_ylim(-1, 1)
    ax.set_xlabel("SST skill (ACC of the basin SST index)", fontsize=13)
    if ylabel:
        ax.set_ylabel("footprint STRUCTURE fidelity", fontsize=14)
    ax.tick_params(labelsize=12, labelleft=ylabel)        # larger axis numbers; Y only left panel
    if legend:
        mk = BMK[basin]                                   # own legend; marker = basin
        leg = ([Line2D([], [], marker=mk, color="0.5", ls="", ms=np.sqrt(SZ[l]),
                       label=f"lead {l}") for l in (1, 2, 3)] +
               [Line2D([], [], marker=mk, mfc="0.6", mec="k", ls="", ms=11, alpha=0.6,
                       label="multi-model mean")])
        if desat:
            leg.append(Line2D([], [], marker=mk, mfc="none", mec="0.3", mew=2.0, ls="", ms=9,
                              label="not robust (hollow)"))
        ax.legend(handles=leg, fontsize=8, loc="lower right", framealpha=0.45,
                  borderpad=0.6, labelspacing=0.5, handletextpad=0.5)


def _mark_cell(ax, j, i, style):
    """Highlight a ROBUST cell (mechanism CI does NOT cross 0) with the chosen style."""
    if style == "border":
        ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, fill=False, edgecolor="k",
                                   linewidth=2.0, zorder=4))
    elif style == "hatch":
        ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, fill=False, hatch="////",
                                   edgecolor="k", linewidth=0, zorder=2.5))
    elif style == "asterisk":
        ax.text(j + 0.34, i - 0.30, "*", ha="center", va="center", fontsize=10,
                color="k", zorder=4)


def _fingerprint(ax, basin, cell, systems, cmap, norm, *, ylabels=False,
                 robust=None, mark="border"):
    """Systems×lead matrix: colour=mechanism, no.=value; grey = fails ACC gate; border = ROBUST."""
    Z = np.full((len(systems), 3), np.nan)
    for i, s in enumerate(systems):
        for j, ld in enumerate((1, 2, 3)):
            if (s, basin, ld) in cell:
                Z[i, j] = cell[(s, basin, ld)][0]
    cmap = cmap.copy(); cmap.set_bad("0.9")     # light grey = missing cell (≠ white of value 0)
    ax.imshow(Z, cmap=cmap, norm=norm, aspect="auto")
    desat = (robust is not None and mark == "desat")
    for i, s in enumerate(systems):
        for j, ld in enumerate((1, 2, 3)):
            if (s, basin, ld) not in cell:
                continue
            val, passes = cell[(s, basin, ld)]
            is_rob = robust is not None and (s, basin, ld) in robust
            if desat:
                # full colour ALWAYS (meaningful bar) + uniform black border. ROBUST → triangular
                # stamp in the upper-right corner. Diagonal hatch = does NOT pass ACC gate.
                ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, fill=False,
                                           edgecolor="k", linewidth=0.6, zorder=4))
                if not passes:
                    ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, fill=False, hatch="/////",
                                               edgecolor="k", linewidth=0, zorder=3.5))
                if is_rob:
                    t = 0.34                      # stamp = upper-right corner triangle
                    ax.add_patch(plt.Polygon([(j + .5 - t, i - .5), (j + .5, i - .5),
                                              (j + .5, i - .5 + t)], closed=True,
                                             facecolor="k", edgecolor="none", zorder=5))
                txtcol = "k"
            else:
                if not passes:                   # fails ACC gate → grey cover (keeps no.)
                    ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, facecolor="0.65",
                                               alpha=0.75, ec="none", zorder=2))
                if robust is not None and mark == "greynum":
                    txtcol = "k" if is_rob else "0.5"    # robust in black, rest grey
                else:
                    txtcol = "k"
                    if is_rob:                            # robust → highlight (border)
                        _mark_cell(ax, j, i, mark)
            ax.text(j, i, f"{val:+.2f}", ha="center", va="center", fontsize=10.5,
                    color=txtcol, zorder=5)
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["L1", "L2", "L3"], fontsize=12)
    ax.set_yticks(range(len(systems)))
    ax.set_yticklabels([SY.display_name(s) if ylabels else "" for s in systems], fontsize=10)
    ax.tick_params(length=0)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--detrend", action="store_true")
    ap.add_argument("--no-fingerprint", action="store_true",
                    help="trajectories only (no systems×lead matrix); default = composite")
    ap.add_argument("--cmap", default=MECH_CMAP, help="mechanism colormap (style test)")
    ap.add_argument("--metric", choices=["combined", "min", "large", "local"], default="combined",
                    help="combined=mean; min=minimum (candidate headline); large/local=signature")
    ap.add_argument("--ic-mark", choices=["desat", "border", "hatch", "asterisk", "greynum", "none"],
                    default="desat", help="ROBUSTNESS encoding (mechanism CI does not cross 0); "
                    "desat=greys the non-robust (canonical), border=border on robust")
    MP.add_output_args(ap, 600)
    args = ap.parse_args()

    cfg = C.load_config()
    suffix = "_detrend" if args.detrend else ""
    mtag = "" if args.metric == "combined" else f"_{args.metric}"
    imtag = "" if args.ic_mark == "desat" else f"_{args.ic_mark}"   # desat = canonical
    mdir = C.data_dir("interim", cfg) / "metrics"
    met = {(r["system"], r["basin"], r["lead"]): r for r in _read(mdir / f"metrics{suffix}.csv")}
    comb = ME.combined_mechanism(cfg, detrend=args.detrend)   # large scale + local + mean
    robust = _robust_set(mdir, suffix, args.metric) if args.ic_mark != "none" else None

    # year-bootstrap CI per system (x=acc_index, y=m1_structure) → for the CI of the diamonds
    bic = {}
    bpath = mdir / f"bootstrap{suffix}.csv"
    if bpath.exists():
        for r in _read(bpath):
            try:
                bic[(r["system"], r["basin"], int(r["lead"]))] = (
                    float(r["acc_index_lo"]), float(r["acc_index_hi"]),
                    float(r["m1_structure_lo"]), float(r["m1_structure_hi"]))
            except (ValueError, KeyError):
                pass
    else:
        print("  [warning] bootstrap.csv missing → diamonds without CI")
        bic = None

    # 95% CI of the multi-model MEAN: average ACROSS SYSTEMS replicate by replicate and
    # 2.5/97.5 percentiles over replicates. Requires the year draw SHARED across systems, which
    # is what bootstrap_reps guarantees (see `_cell_reps` in 07_bootstrap.py). It is NOT the mean
    # of the individual CIs (that one is kept in fig5_multimodel.csv with suffix _persys).
    reps = None
    rpath = mdir / f"bootstrap_reps{suffix}.npz"
    if rpath.exists():
        reps = np.load(rpath)
    else:
        print("  [warning] bootstrap_reps.npz missing → diamonds without CI "
              "(generate it with: python scripts/07_bootstrap.py --jobs 8)")

    def _mean_ci(basin, lead, syss):
        """(xlo, xhi, ylo, yhi) of the 95% CI of the multi-model mean, or None."""
        if reps is None:
            return None
        out = []
        for k in ("acc_index", "m1_structure"):
            a = [reps[f"{s}|{basin}|{lead}|{k}"] for s in syss
                 if f"{s}|{basin}|{lead}|{k}" in reps]
            if not a:
                return None
            m = np.nanmean(np.vstack(a), axis=0)          # mean across systems, per replicate
            out += [float(np.nanpercentile(m, 2.5)), float(np.nanpercentile(m, 97.5))]
        return tuple(out)

    # group by (basin, system) → trajectory; and flat lookup per cell (mech + gate)
    traj = {}
    cell = {}
    for k, m in met.items():
        if k not in comb:
            continue
        sys_, basin, lead = k[0], k[1], int(k[2])
        mc = comb[k][MKEY[args.metric]]
        traj.setdefault((basin, sys_), []).append(
            (lead, float(m["acc_index"]), float(m["m1_structure"]), mc, sys_))
        cell[(sys_, basin, lead)] = (mc, m["acc_passes"] == "True")
    for v in traj.values():
        v.sort()
    systems = SY.order_systems({s for (_, s) in traj})     # Table 1 order (not alphabetical)

    # join guard: name lost cells; stop unless the loss is the known CFSv2 exclusion
    ME.check_join(cell, {f"metrics{suffix}": met, f"mechanism{suffix}": comb},
                  label=f"10 metrics x mechanism{suffix}")
    for metric in {args.metric, "combined"}:           # displayed marks + the combined dump
        src = _robust_source(mdir, suffix, metric)
        if src is not None:
            ME.check_coverage(cell, src[1], label=f"10 robustness lookup{suffix}", name=src[0])
    if bic is not None:
        ME.check_coverage(cell, bic, label=f"10 CI lookup{suffix}", name=f"bootstrap{suffix}.csv")
    if reps is not None:
        ME.check_coverage(cell, [tuple(k.split("|")[:3]) for k in reps.files if "|" in k],
                          label=f"10 CI lookup{suffix}", name=f"bootstrap_reps{suffix}.npz")

    mmic = {}
    for basin in BASINS:
        for ld in (1, 2, 3):
            syss = sorted({s for (b, s), v in traj.items() if b == basin
                           and any(pt[0] == ld for pt in v)})
            ci = _mean_ci(basin, ld, syss)
            if ci is not None:
                mmic[(basin, ld)] = ci

    # dumps (source of the numbers in the text). Independent of --metric/--ic-mark: always
    # COMBINED mechanism (mean large scale+local); robustness = mean_lo > 0 of combined bootstrap.
    comb_rob = _robust_set(mdir, suffix, "combined") or set()
    with open(mdir / f"fig5_points{suffix}.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["system", "basin", "lead", "acc_index", "m1_structure", "mech_mean",
                    "robust", "acc_passes"])
        for k, m in sorted(met.items()):
            if k not in comb:
                continue
            sys_, basin, lead = k[0], k[1], int(k[2])
            w.writerow([sys_, basin, lead, m["acc_index"], m["m1_structure"],
                        repr(comb[k]["mean"]), (sys_, basin, lead) in comb_rob,
                        m["acc_passes"] == "True"])
    print(f"OK -> {mdir / f'fig5_points{suffix}.csv'}")

    # multi-model: means per (basin, lead) + 95% CI OF THE MEAN (error bars drawn) and,
    # for comparison, the mean of the per-system CIs drawn before (suffix _persys).
    with open(mdir / f"fig5_multimodel{suffix}.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["basin", "lead", "n", "acc_index", "m1_structure", "mech_mean",
                    "acc_lo", "acc_hi", "struct_lo", "struct_hi",
                    "n_ci_persys", "acc_lo_persys", "acc_hi_persys",
                    "struct_lo_persys", "struct_hi_persys"])
        for basin in BASINS:
            for ld in (1, 2, 3):
                cs = [p for (b, _), v in traj.items() if b == basin for p in v if p[0] == ld]
                if not cs:
                    continue
                rows = [bic[(c[4], basin, ld)] for c in cs
                        if bic is not None and (c[4], basin, ld) in bic]
                ps = ([repr(float(np.mean([r[k] for r in rows]))) for k in range(4)]
                      if rows else ["", "", "", ""])
                ci = mmic.get((basin, ld))
                # mech ALWAYS combined (not c[3], which would follow --metric and pollute the CSV)
                mech = float(np.mean([comb[(c[4], basin, str(ld))]["mean"] for c in cs]))
                w.writerow([basin, ld, len(cs)] +
                           [repr(float(np.mean([c[i] for c in cs]))) for i in (1, 2)] +
                           [repr(mech)] +
                           ([repr(v) for v in ci] if ci else ["", "", "", ""]) +
                           [len(rows)] + ps)
    print(f"OK -> {mdir / f'fig5_multimodel{suffix}.csv'}")

    figd = MP.figure_dir(args)
    filt = "detrended (attribution)" if args.detrend else "full signal (primary)"
    cmap = plt.get_cmap(args.cmap); norm = plt.Normalize(MECH_VMIN, MECH_VMAX)
    ctag = "" if args.cmap == MECH_CMAP else f"_{args.cmap}"   # style test tag

    if not args.no_fingerprint:
        fig = plt.figure(figsize=(16, 11))
        gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.55], hspace=0.16, wspace=0.1,
                              left=0.07, right=0.98, top=0.95, bottom=0.10)
        for j, basin in enumerate(BASINS):
            axs = fig.add_subplot(gs[0, j])
            _scatter(axs, basin, traj, cmap, norm, ylabel=(j == 0), legend=True,
                     robust=robust, mark=args.ic_mark, mmic=mmic)
            axs.set_title(basin, fontsize=16, color=COL[basin], fontweight="bold")
            _plet(axs, "abc"[j])
            axf = fig.add_subplot(gs[1, j])
            _fingerprint(axf, basin, cell, systems, cmap, norm, ylabels=(j == 0),
                         robust=robust, mark=args.ic_mark)
            _plet(axf, "def"[j], inside=False)
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
        cax = fig.add_axes([0.27, 0.036, 0.46, 0.030])     # horizontal, centred, ~46% of width
        cb = fig.colorbar(sm, cax=cax, orientation="horizontal",
                          ticks=[-1, -0.5, 0, 0.5, 1])
        cb.set_label(MLABEL[args.metric], size=14)         # same as "footprint STRUCTURE fidelity"
        cb.ax.tick_params(labelsize=13)
        # no embedded title: the figure number lives only in the manuscript caption.
        # combined = body (F6); large/local = supplementary S11/S12 (per-signature replicas).
        SUP = {"large": "S11", "local": "S12"}
        prefix = f"fig{SUP[args.metric]}" if args.metric in SUP else "fig6"
        out = figd / f"{prefix}_trajectories_fingerprint{mtag}{imtag}{suffix}{ctag}.png"
    else:
        fig, axes = plt.subplots(1, 3, figsize=(16, 5.6), sharex=True, sharey=True)
        for k, (ax, basin) in enumerate(zip(axes, BASINS)):
            _scatter(ax, basin, traj, cmap, norm, ylabel=(basin == BASINS[0]),
                     legend=True, robust=robust, mark=args.ic_mark, mmic=mmic)
            ax.set_title(basin, fontsize=12, color=COL[basin], fontweight="bold")
            _plet(ax, "abc"[k])
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
        cb = fig.colorbar(sm, ax=axes, fraction=0.022, pad=0.015)
        cb.set_label(MLABEL[args.metric], size=9)
        # no embedded title
        out = figd / f"fig6_trajectories{mtag}{suffix}.png"

    fig.savefig(out, dpi=args.dpi, bbox_inches="tight")
    print(f"OK -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
