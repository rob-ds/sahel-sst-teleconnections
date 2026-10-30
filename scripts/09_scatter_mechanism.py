#!/usr/bin/env python
"""M3 scatter with the MECHANISM as third dimension (Step B integrated in D-12/D-13).

Joins metrics{,_detrend}.csv (ACC skill + footprint fidelity) with mechanism{,_detrend}.csv
(circulation fidelity) by (system, basin, lead) and draws the full causal chain
skill → mechanism → footprint in two panels:

  (a) Central M3 + mechanism in COLOUR: X = skill (ACC of the SST index), Y = footprint STRUCTURE
      fidelity (m1_structure @WAfr), colour = mechanism congruence, marker = basin,
      size = lead, edge = passes ACC gate.  → "does skill translate into fidelity, and does
      mechanism mediate it?" (high colour should accompany high Y).
  (b) Causal link mechanism→rainfall: X = mechanism congruence (circulation), Y = footprint
      STRUCTURE fidelity. colour = basin.  → "do those that reproduce the circulation reproduce
      the rainfall response?"

PRIMARY = full signal; `--detrend` = attribution supplement.

Usage:
    python scripts/09_scatter_mechanism.py
    python scripts/09_scatter_mechanism.py --detrend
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
from sahelsst.plotting import maps as MP
from sahelsst.analysis import mechanism as ME

BASINS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}
BMK = {"PAC": "o", "ATL": "s", "MED": "^"}        # marker = basin
LSZ = {1: 130, 2: 80, 3: 45}                          # size = lead (convention: larger = less lag)
# Spectral_r: diverging WITHOUT white (blue=−, green-yellow≈0, red=+) → everything coloured
MECH_CMAP = "Spectral_r"; MECH_VMIN, MECH_VMAX = -1.0, 1.0
# mechanism metric to show: combined (headline) or each signature separately (supplementary)
MKEY = {"combined": "mean", "min": "min", "large": "large", "local": "local"}
MLABEL = {"combined": "MECHANISM fidelity (mean large-scale + local)",
          "min": "MECHANISM fidelity (min large-scale/local)",
          "large": "large-scale mechanism fidelity (congruence)",
          "local": "local mechanism fidelity (congruence)"}


def _read(path):
    return list(csv.DictReader(open(path)))


def _plet(ax, letter):
    """Panel letter (standard format): white box in the upper-left corner."""
    ax.text(0.025, 0.975, f"({letter})", transform=ax.transAxes, va="top", ha="left",
            fontsize=13, fontweight="bold", zorder=10,
            bbox=dict(boxstyle="square,pad=0.25", fc="white", ec="0.4", lw=0.6))


def _faceted(rows, figd, suffix, filt, mlabel, mtag):
    """3 panels by basin, ALL leads (size=lead): X=skill, Y=footprint, colour=mechanism."""
    fig, axes = plt.subplots(1, 3, figsize=(16, 5.6), sharex=True, sharey=True)
    sm = plt.cm.ScalarMappable(cmap=MECH_CMAP, norm=plt.Normalize(MECH_VMIN, MECH_VMAX))
    for ax, basin in zip(axes, BASINS):
        sub = [r for r in rows if r["basin"] == basin]
        for r in sub:
            ax.scatter(r["skill"], r["fp_structure"], c=[r["mech"]], cmap=MECH_CMAP,
                       vmin=MECH_VMIN, vmax=MECH_VMAX, s=LSZ[r["lead"]],
                       alpha=0.95 if r["passes"] else 0.4,
                       edgecolors="k" if r["passes"] else "0.6", linewidths=0.7, zorder=3)
        ax.axhline(0, color="grey", lw=.6)
        ax.set_xlim(0, 1); ax.set_ylim(-1, 1)
        ax.set_xlabel("skill — ACC of SST index")
        ax.set_title(basin, fontsize=12, color=COL[basin], fontweight="bold")
    axes[0].set_ylabel("footprint STRUCTURE fidelity\n(m1_structure @WAfr)")
    # size=lead legend (in the first panel)
    leg = [Line2D([], [], marker="o", color="0.4", ls="", ms=np.sqrt(LSZ[l]), label=f"lead {l}")
           for l in (1, 2, 3)]
    axes[0].legend(handles=leg, fontsize=8, loc="lower right", title="size")
    # annotate MED as counterexample
    axes[2].annotate("skill without mechanism\n(counterexample)", xy=(0.62, -0.05),
                     xytext=(0.30, -0.78), fontsize=8.5, color="#7a3b00",
                     arrowprops=dict(arrowstyle="->", color="#7a3b00", lw=1.0))
    cb = fig.colorbar(sm, ax=axes, fraction=0.022, pad=0.015)
    cb.set_label(mlabel, size=9)
    fig.suptitle(f"faceted by basin (size=lead): skill → mechanism (colour) → footprint "
                 f"— {filt}", fontsize=13)
    out = figd / f"scatter_mechanism_faceted{mtag}{suffix}.png"
    fig.savefig(out, dpi=130, bbox_inches="tight")
    print(f"OK -> {out}")
    return 0


def _draw_causal(ax, rows, mlabel, legend=True):
    """Draw the causal link mechanism→footprint in `ax` (2D CI + fill=robust).

    `legend=False` for F7 (synthesis): the legend is shared and goes outside, below both panels."""
    for r in rows:
        c = COL[r["basin"]]
        if r["mech_lo"] is not None:                          # 95% CI as segments (lo–hi)
            ax.plot([r["mech_lo"], r["mech_hi"]], [r["fp_structure"]] * 2, color=c,
                    lw=0.5, alpha=0.22, zorder=2)
        if r["fp_lo"] is not None:
            ax.plot([r["mech"]] * 2, [r["fp_lo"], r["fp_hi"]], color=c, lw=0.5, alpha=0.22, zorder=2)
        ax.scatter(r["mech"], r["fp_structure"], marker=BMK[r["basin"]], s=LSZ[r["lead"]],
                   facecolor=c if r["robust"] else "none",
                   edgecolors="0.25" if r["robust"] else c,
                   linewidths=0.8 if r["robust"] else 2.2, alpha=0.9, zorder=3)
    xs = np.array([r["mech"] for r in rows if r["passes"]])
    ys = np.array([r["fp_structure"] for r in rows if r["passes"]])
    if len(xs) > 2:
        b1, b0 = np.polyfit(xs, ys, 1)
        rr = np.corrcoef(xs, ys)[0, 1]
        xx = np.linspace(xs.min(), xs.max(), 50)
        ax.plot(xx, b0 + b1 * xx, color="0.3", lw=1.4, ls="--",
                label=f"fit (gate-passing): r={rr:+.2f}")
    ax.axhline(0, color="grey", lw=.6); ax.axvline(0, color="grey", lw=.6)
    ax.set_xlim(-0.6, 1); ax.set_ylim(-1, 1)
    ax.set_xlabel(mlabel)
    ax.set_ylabel("footprint STRUCTURE fidelity")
    if legend:
        leg = ([Line2D([], [], marker=BMK[b], color=COL[b], ls="", ms=9, label=b) for b in BASINS] +
               [Line2D([], [], marker="o", color="0.5", ls="", ms=np.sqrt(LSZ[l]),
                       label=f"lead {l}") for l in (1, 2, 3)] +
               [Line2D([], [], marker="o", mfc="0.35", mec="k", mew=1.0, ls="", ms=10,
                       label="filled: robust mean"),
                Line2D([], [], marker="o", mfc="none", mec="0.35", mew=2.2, ls="", ms=10,
                       label="open: CI crosses 0"),
                Line2D([], [], color="0.3", ls="--", label="fit (gate-passing)")])
        ax.legend(handles=leg, fontsize=9, ncol=2, loc="lower right", framealpha=0.92,
                  borderpad=0.6, labelspacing=0.6, handletextpad=0.5, columnspacing=1.2)


def _draw_coherence(ax, rows):
    """Draw the signature coherence (large scale vs local) in `ax`; fill = robust."""
    ax.plot([-1, 1], [-1, 1], ls=":", color="0.6", lw=1.0, zorder=1)        # 1:1 (key in legend)
    for r in rows:
        c = COL[r["basin"]]
        if r["large_lo"] is not None:                          # 95% CI per signature (lo–hi)
            ax.plot([r["large_lo"], r["large_hi"]], [r["local"]] * 2, color=c,
                    lw=0.5, alpha=0.22, zorder=2)
            ax.plot([r["large"]] * 2, [r["local_lo"], r["local_hi"]], color=c,
                    lw=0.5, alpha=0.22, zorder=2)
        ax.scatter(r["large"], r["local"], marker=BMK[r["basin"]], s=LSZ[r["lead"]],
                   facecolor=c if r["robust"] else "none",
                   edgecolors="0.25" if r["robust"] else c,
                   linewidths=0.8 if r["robust"] else 2.2, alpha=0.9, zorder=3)
    ax.axhline(0, color="grey", lw=.6); ax.axvline(0, color="grey", lw=.6)
    ax.set_xlim(-1, 1); ax.set_ylim(-1, 1); ax.set_aspect("equal")
    ax.set_xlabel("large-scale mechanism fidelity")
    ax.set_ylabel("local mechanism fidelity")
    # annotations moved to the caption: "both signatures (closed mechanism)" in the top corner,
    # the key (fill=robust, bars=95% CI per signature X=large scale/Y=local) and the dotted 1:1.


def _causal(rows, figd, suffix, filt, mlabel, mtag):
    """Standalone F7 (one panel): causal link mechanism→footprint with CI."""
    fig, ax = plt.subplots(figsize=(7.8, 6.8))
    _draw_causal(ax, rows, mlabel)
    ax.set_title(f"causal link: mechanism → rainfall response (95% CI) — {filt}", fontsize=11)
    out = figd / f"scatter_causal{mtag}{suffix}.png"
    fig.savefig(out, dpi=130, bbox_inches="tight")
    print(f"OK -> {out}")
    return 0


def _synthesis(rows, figd, suffix, filt, mlabel, mtag, dpi):
    """TWO-panel F7: (a) causal link mechanism→footprint; (b) signature coherence."""
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(14.5, 7.0))
    _draw_causal(axA, rows, mlabel, legend=False)         # shared legend outside
    _plet(axA, "a")
    # fit correlations over gate-passing cells, read from the dump written by `_dump` (not hard-coded)
    stp = C.data_dir("interim", C.load_config()) / "metrics" / f"fig6_stats{mtag}{suffix}.csv"
    rfit = {r["basin"]: float(r["value"]) for r in csv.DictReader(open(stp))
            if r["panel"] == "a" and r["statistic"] == "fit_gate_r"}
    axA.text(0.98, 0.03, "r (gate-passing): " + " · ".join(
                 f"{'all' if b == 'ALL' else b} {rfit[b]:+.2f}" for b in ("ALL",) + BASINS),
             transform=axA.transAxes, ha="right", va="bottom", fontsize=9.5, zorder=10,
             bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="0.5", lw=0.6, alpha=0.92))
    _draw_coherence(axB, rows)
    _plet(axB, "b")

    # SHARED legend (applies to both panels), outside and below, in a single row;
    # includes the key for the dotted 1:1 line of panel (b)
    handles = ([Line2D([], [], marker=BMK[b], color=COL[b], ls="", ms=9, label=b) for b in BASINS] +
               [Line2D([], [], marker="o", color="0.5", ls="", ms=np.sqrt(LSZ[l]),
                       label=f"lead {l}") for l in (1, 2, 3)] +
               [Line2D([], [], marker="o", mfc="0.35", mec="k", mew=1.0, ls="", ms=10,
                       label="filled: robust mean"),
                Line2D([], [], marker="o", mfc="none", mec="0.35", mew=2.2, ls="", ms=10,
                       label="open: CI crosses 0"),
                Line2D([], [], color="0.3", ls="--", label="fit (gate-passing)"),
                Line2D([], [], color="0.6", ls=":", label="1:1 (equal signatures)")])
    fig.legend(handles=handles, loc="lower center", ncol=len(handles), fontsize=9,
               bbox_to_anchor=(0.5, 0.045), frameon=False,
               handletextpad=0.5, columnspacing=1.1, borderpad=0.7)
    fig.subplots_adjust(bottom=0.16)
    # No in-image text (neither a figure title nor panel titles): what each panel shows lives
    # only in the manuscript caption. This holds for BOTH outputs of this function (F7 and S14).
    # combined = body (F7); combined+detrend = supplementary S14 (interannual attribution of F7).
    prefix = "figS14" if (suffix == "_detrend" and mtag == "") else "fig7"
    out = figd / f"{prefix}_mechanism_synthesis{mtag}{suffix}.png"
    fig.savefig(out, dpi=dpi, bbox_inches="tight")
    print(f"OK -> {out}")
    return 0


def _pearson_fit(x, y):
    """Least-squares line and Pearson r (same calls as the dashed fit in `_draw_causal`)."""
    x = np.asarray(x, float); y = np.asarray(y, float)
    if len(x) <= 2:
        return np.nan, np.nan, np.nan, len(x)
    b1, b0 = np.polyfit(x, y, 1)
    return float(b1), float(b0), float(np.corrcoef(x, y)[0, 1]), len(x)


def _dump(rows, mdir, suffix, mtag, pref):
    """Write the plotted rows and the panel statistics (source of the numbers in the text).

    fig6_points{mtag}{suffix}.csv : exactly the `rows` the figure draws, one per cell.
    fig6_stats{mtag}{suffix}.csv  : long format (panel, basin, statistic, value); basin=ALL = pooled.
      (a) fit of fp_structure on the mechanism metric over gate-passing cells (the dashed line),
          pooled and per basin, plus r over all cells pooled for reference.
      (b) signature coherence per basin: robust-positive counts per signature, their overlap,
          distribution of large/local, r(large, local) and cells with local > large.
    """
    cols = ["system", "basin", "lead", f"mech_{pref}", "mech_lo", "mech_hi", "robust",
            "fp_structure", "fp_lo", "fp_hi", "large", "large_lo", "large_hi",
            "local", "local_lo", "local_hi", "acc_passes"]
    keys = ["system", "basin", "lead", "mech", "mech_lo", "mech_hi", "robust",
            "fp_structure", "fp_lo", "fp_hi", "large", "large_lo", "large_hi",
            "local", "local_lo", "local_hi", "passes"]
    with open(mdir / f"fig6_points{mtag}{suffix}.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for r in sorted(rows, key=lambda r: (r["basin"], r["system"], r["lead"])):
            w.writerow(["" if r[k] is None else (repr(r[k]) if isinstance(r[k], float) else r[k])
                        for k in keys])

    stats = []
    def add(panel, basin, name, value):
        stats.append([panel, basin, name, value])

    # (a) dashed fit: gate-passing cells, pooled and per basin; r over all cells for reference
    for basin in ("ALL",) + BASINS:
        sub = [r for r in rows if basin == "ALL" or r["basin"] == basin]
        gp = [r for r in sub if r["passes"]]
        b1, b0, rr, n = _pearson_fit([r["mech"] for r in gp], [r["fp_structure"] for r in gp])
        add("a", basin, "fit_gate_slope", b1); add("a", basin, "fit_gate_intercept", b0)
        add("a", basin, "fit_gate_r", rr); add("a", basin, "fit_gate_n", n)
        add("a", basin, "n_cells", len(sub))
        add("a", basin, "n_robust", sum(r["robust"] for r in sub))
    _, _, r_all, n_all = _pearson_fit([r["mech"] for r in rows], [r["fp_structure"] for r in rows])
    add("a", "ALL", "r_all_cells", r_all); add("a", "ALL", "n_all_cells", n_all)

    # (b) coherence of the two signatures, per basin
    for basin in BASINS:
        sub = [r for r in rows if r["basin"] == basin]
        lg = np.array([r["large"] for r in sub]); lc = np.array([r["local"] for r in sub])
        lg_pos = [r["large_lo"] is not None and r["large_lo"] > 0 for r in sub]
        lc_pos = [r["local_lo"] is not None and r["local_lo"] > 0 for r in sub]
        add("b", basin, "n_large_lo_pos", sum(lg_pos))
        add("b", basin, "n_local_lo_pos", sum(lc_pos))
        add("b", basin, "n_both_lo_pos", sum(a and b for a, b in zip(lg_pos, lc_pos)))
        for name, v in (("large", lg), ("local", lc)):
            add("b", basin, f"{name}_median", float(np.median(v)))
            add("b", basin, f"{name}_min", float(v.min())); add("b", basin, f"{name}_max", float(v.max()))
        add("b", basin, "r_large_local", float(np.corrcoef(lg, lc)[0, 1]))
        add("b", basin, "n_local_gt_large", int((lc > lg).sum()))
        add("b", basin, "n_cells", len(sub))

    with open(mdir / f"fig6_stats{mtag}{suffix}.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["panel", "basin", "statistic", "value"])
        for row in stats:
            w.writerow(row[:3] + [repr(row[3]) if isinstance(row[3], float) else row[3]])
    print(f"OK -> {mdir / f'fig6_points{mtag}{suffix}.csv'} , fig6_stats{mtag}{suffix}.csv")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--detrend", action="store_true")
    ap.add_argument("--layout", choices=["pooled", "faceted", "causal", "synthesis"], default="pooled",
                    help="pooled=exploration; faceted=3 panels/basin; causal=F7 1 panel; "
                         "synthesis=F7 manuscript 2 panels (causal + coherence)")
    ap.add_argument("--metric", choices=["combined", "min", "large", "local"], default="combined",
                    help="combined=mean; min=minimum (candidate headline); large/local=signature")
    MP.add_output_args(ap, 600)
    args = ap.parse_args()

    cfg = C.load_config()
    suffix = "_detrend" if args.detrend else ""
    mtag = "" if args.metric == "combined" else f"_{args.metric}"
    mlabel = MLABEL[args.metric]
    mdir = C.data_dir("interim", cfg) / "metrics"

    met = {(r["system"], r["basin"], r["lead"]): r
           for r in _read(mdir / f"metrics{suffix}.csv")}
    comb = ME.combined_mechanism(cfg, detrend=args.detrend)   # mean large scale + local
    pref = MKEY[args.metric]                                  # mean/min/large/local
    # bootstrap CI: mechanism (combined) and footprint (M4) — for error bars in F7
    def _try(path):
        p = mdir / path
        return {(r["system"], r["basin"], r["lead"]): r for r in _read(p)} if p.exists() else {}
    bmech = _try(f"mechanism_boot_combined{suffix}.csv")
    bfoot = _try(f"bootstrap{suffix}.csv")

    # inner join (combined mechanism: ncep_s2 ATL/MED not evaluable for lack of q850)
    rows = []
    for k, m in met.items():
        if k not in comb:
            continue
        bm, bf = bmech.get(k), bfoot.get(k)
        rows.append(dict(
            system=k[0], basin=k[1], lead=int(k[2]),
            skill=float(m["acc_index"]),
            fp_structure=float(m["m1_structure"]),
            mech=comb[k][pref],
            large=comb[k]["large"], local=comb[k]["local"],
            passes=m["acc_passes"] == "True",
            mech_lo=float(bm[f"{pref}_lo"]) if bm else None,
            mech_hi=float(bm[f"{pref}_hi"]) if bm else None,
            robust=bool(bm) and bool(ME.is_robust(bm[f"{pref}_lo"])),
            fp_lo=float(bf["m1_structure_lo"]) if bf else None,
            fp_hi=float(bf["m1_structure_hi"]) if bf else None,
            large_lo=float(bm["large_lo"]) if bm else None,
            large_hi=float(bm["large_hi"]) if bm else None,
            local_lo=float(bm["local_lo"]) if bm else None,
            local_hi=float(bm["local_hi"]) if bm else None,
        ))
    print(f"join: {len(rows)} cells (metrics {len(met)} ∩ combined mechanism {len(comb)})")
    cells = [(r["system"], r["basin"], r["lead"]) for r in rows]
    ME.check_join(cells, {f"metrics{suffix}": met, f"mechanism{suffix}": comb},
                  label=f"09 metrics x mechanism{suffix}")
    for name, lut in ((f"mechanism_boot_combined{suffix}", bmech), (f"bootstrap{suffix}", bfoot)):
        if lut:                                  # absent file = no CI drawn (existing behaviour)
            ME.check_coverage(cells, lut, label=f"09 CI lookup{suffix}", name=name)
    _dump(rows, mdir, suffix, mtag, pref)      # tagged by metric: other metrics never overwrite F7

    figd = MP.figure_dir(args)
    filt = "detrended (attribution)" if args.detrend else "full signal (primary)"

    if args.layout == "faceted":
        return _faceted(rows, figd, suffix, filt, mlabel, mtag)
    if args.layout == "causal":
        return _causal(rows, figd, suffix, filt, mlabel, mtag)
    if args.layout == "synthesis":
        return _synthesis(rows, figd, suffix, filt, mlabel, mtag, args.dpi)

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(15, 6.5))

    # (a) central M3 + mechanism in colour
    for r in rows:
        axA.scatter(r["skill"], r["fp_structure"], c=[r["mech"]], cmap=MECH_CMAP,
                    vmin=MECH_VMIN, vmax=MECH_VMAX, marker=BMK[r["basin"]],
                    s=LSZ[r["lead"]], alpha=0.9 if r["passes"] else 0.35,
                    edgecolors="k" if r["passes"] else "none", linewidths=0.6, zorder=3)
    axA.axhline(0, color="grey", lw=.6)
    axA.set_xlim(0, 1); axA.set_ylim(-1, 1)
    axA.set_xlabel("skill — ACC of the basin SST index (D-10)")
    axA.set_ylabel("footprint STRUCTURE fidelity (m1_structure @WAfr)")
    axA.set_title("(a) central M3 + mechanism in colour")
    sm = plt.cm.ScalarMappable(cmap=MECH_CMAP,
                               norm=plt.Normalize(MECH_VMIN, MECH_VMAX))
    cb = fig.colorbar(sm, ax=axA, fraction=0.046, pad=0.02)
    cb.set_label(mlabel, size=9)
    legA = ([Line2D([], [], marker=BMK[b], color="0.3", ls="", label=b) for b in BASINS] +
            [Line2D([], [], marker="o", color="0.3", ls="", ms=np.sqrt(LSZ[l]),
                    label=f"lead {l}") for l in (1, 2, 3)] +
            [Line2D([], [], marker="o", mfc="0.6", mec="k", ls="", label="passes gate")])
    axA.legend(handles=legA, fontsize=8, ncol=2, loc="lower right")

    # (b) causal link mechanism → footprint
    for r in rows:
        axB.scatter(r["mech"], r["fp_structure"], c=COL[r["basin"]],
                    marker=BMK[r["basin"]], s=LSZ[r["lead"]],
                    alpha=0.9 if r["passes"] else 0.35,
                    edgecolors="k" if r["passes"] else "none", linewidths=0.6, zorder=3)
    # global trend (only cells passing the gate)
    xs = np.array([r["mech"] for r in rows if r["passes"]])
    ys = np.array([r["fp_structure"] for r in rows if r["passes"]])
    if len(xs) > 2:
        b1, b0 = np.polyfit(xs, ys, 1)
        rr = np.corrcoef(xs, ys)[0, 1]
        xx = np.linspace(xs.min(), xs.max(), 50)
        axB.plot(xx, b0 + b1 * xx, color="0.3", lw=1.2, ls="--",
                 label=f"fit (gate-passing): r={rr:+.2f}")
    axB.axhline(0, color="grey", lw=.6); axB.axvline(0, color="grey", lw=.6)
    axB.set_xlim(-0.3, 1); axB.set_ylim(-1, 1)
    axB.set_xlabel(mlabel)
    axB.set_ylabel("footprint STRUCTURE fidelity (m1_structure @WAfr)")
    axB.set_title("(b) causal link: mechanism → rainfall response")
    legB = ([Line2D([], [], marker=BMK[b], color=COL[b], ls="", label=b) for b in BASINS] +
            [Line2D([], [], color="0.3", ls="--", label="fit (gate-passing)")])
    axB.legend(handles=legB, fontsize=8, loc="lower right")

    fig.suptitle(f"Fidelity chain skill → mechanism → footprint (mode 1) — {filt}",
                 fontsize=13)
    out = figd / f"scatter_mechanism{mtag}{suffix}.png"
    fig.savefig(out, dpi=130, bbox_inches="tight")
    print(f"OK -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
