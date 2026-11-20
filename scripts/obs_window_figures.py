#!/usr/bin/env python
"""Figures S18 and S19 of the sliding-observed-window experiment (see `obs_window_similarity.py`).

Both are written to `figures/diagnostic/`, named by manuscript number; the number lives only
in the PNG filename and in the caption, never inside the image:

  figS18_footprint_similarity_sliding.png -- per basin, the median rainfall-footprint
      similarity of the system x lead cells against each observed window, with the
      10th-90th percentile band across cells, the SST-map similarity as a second line, the
      observed rUZ of the window and the GPCC gauge density on secondary axes, and the
      centre of each of the two fixed stages marked with a dashed vertical.

  figS19_atl_mode_windows_maps.png -- the observed ATL homogeneous SST map and rainfall
      footprint for 1942-1987 and for 1993-2016, next to the multi-model composite at
      lead 1, on common colour scales.
"""
from __future__ import annotations

import argparse
import csv
from collections import defaultdict

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from sahelsst import config as C
from sahelsst.plotting import maps as MP
from sahelsst.plotting import style as STY
from sahelsst.analysis import obs_windows as OW

BASINS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}
# The two fixed stages of the experiment. Their CENTRE is marked with a dashed vertical; the
# spans themselves are NOT shaded, because this axis runs on the window centre year and a
# calendar-year span would cover every window centred inside it, not the stage itself.
STAGES = ((1942, 1964), (1965, 1987))
MAP_WINDOWS = ((1942, 1987), (1993, 2016))
TICK_STEP = 8               # label every 8th window: 10 ticks, both ends included


# --------------------------------------------------------------------------- #
def _read_windows(cfg):
    """footprint_similarity_windows.csv grouped by (basin, field, domain, window start)."""
    path = C.data_dir("interim", cfg) / "footprint_similarity_windows.csv"
    rows = list(csv.DictReader(open(path)))
    for r in rows:
        for k in ("window_start", "window_end", "lead"):
            r[k] = int(r[k])
        for k in ("obs_scf", "obs_ruz", "gauges_sahel", "gauges_waf",
                  "congruence", "pattern_corr"):
            r[k] = float(r[k])
    return rows


def _series(rows, basin, field, domain, metric="congruence"):
    """Median and 10-90th percentile across the system x lead cells, per window centre year."""
    by = defaultdict(list)
    meta = {}
    for r in rows:
        if r["basin"] != basin or r["field"] != field or r["domain"] != domain:
            continue
        if r["system"] == "composite":
            continue
        by[r["window_start"]].append(r[metric])
        meta[r["window_start"]] = r
    starts = sorted(by)
    centre = np.array([(meta[s]["window_start"] + meta[s]["window_end"]) / 2 for s in starts])
    vals = [np.asarray(by[s], float) for s in starts]
    return dict(
        centre=centre,
        start=np.array([meta[s]["window_start"] for s in starts]),
        end=np.array([meta[s]["window_end"] for s in starts]),
        median=np.array([np.nanmedian(v) for v in vals]),
        p10=np.array([np.nanpercentile(v, 10) for v in vals]),
        p90=np.array([np.nanpercentile(v, 90) for v in vals]),
        ruz=np.array([meta[s]["obs_ruz"] for s in starts]),
        scf=np.array([meta[s]["obs_scf"] for s in starts]),
        gauges=np.array([meta[s]["gauges_sahel"] for s in starts]),
        n_cells=len(vals[0]) if vals else 0,
    )


def figure_sliding(cfg, rows, out_path, dpi):
    """Three panels, one per basin, against the window centre year.

    The rainfall footprint carries the manuscript's two facets: the RESPONSE (congruence over
    the Sahel box, with the across-cell band) and the STRUCTURE (centred pattern correlation
    over West Africa, where the Guinea-Sahel dipole lives). The SST map is the third line, so
    a shift in the predictor pattern can be told apart from a shift in the rainfall response.
    """
    fig, axes = plt.subplots(len(BASINS), 1, figsize=STY.size(STY.FULL_W, 175), sharex=True)
    handles = None
    for i, (ax, basin) in enumerate(zip(axes, BASINS)):
        rain = _series(rows, basin, "rain", "sahel")
        struct = _series(rows, basin, "rain", "west_africa", metric="pattern_corr")
        sst = _series(rows, basin, "sst", "mca_box")
        x = rain["centre"]

        # Each fixed stage sits on this axis at its own centre year. Only the top panel
        # carries the text, so the two lines are not read as two more sliding windows.
        for y0, y1 in STAGES:
            xc = (y0 + y1) / 2
            ax.axvline(xc, color="0.45", lw=STY.LW_EDGE, ls=(0, (6, 3)), zorder=1)
            if i == 0:
                ax.text(xc - 0.7, 0.02, f"stage {y0}\u2013{y1}",
                        transform=ax.get_xaxis_transform(), rotation=90, rotation_mode="anchor",
                        ha="left", va="bottom", fontsize=STY.FS_ANNOT, color="0.35", zorder=4)
        ax.axhline(0, color="0.5", lw=STY.LW_GRID)

        ax.fill_between(x, rain["p10"], rain["p90"], color=COL[basin], alpha=0.18, lw=0,
                        label=f"10th\u201390th percentile across the {rain['n_cells']} cells")
        ax.plot(x, rain["median"], color=COL[basin], lw=1.3,
                label="rainfall footprint at the Sahel box")
        ax.plot(x, struct["median"], color=COL[basin], lw=0.9, ls=(0, (4, 1.5)),
                label="footprint structure over West Africa")
        ax.plot(x, sst["median"], color="0.15", lw=0.9, ls=(0, (1, 1.2)),
                label="SST map over the MCA domain")
        ax.set_ylim(-1.05, 1.05)
        ax.set_ylabel("similarity to the observed mode\nof that window")
        # Panel letter in the style of the other supplementary figures, with the basin name
        # immediately to its right on the same line.
        lab = MP.panel_label(ax, "abc"[i])
        ax.annotate(basin, xy=(1, 0.5), xycoords=lab, xytext=(3, 0), textcoords="offset points",
                    fontsize=STY.FS_LETTER, fontweight="bold", color=COL[basin],
                    va="center", ha="left", zorder=10)

        ax2 = ax.twinx()
        ax2.plot(x, rain["ruz"], color="#6a1b9a", lw=0.8, ls="-", alpha=0.85,
                 label="observed rUZ of the window")
        ax2.set_ylim(0, 1.0)
        ax2.set_ylabel("observed rUZ", color="#6a1b9a")
        ax2.tick_params(axis="y", labelcolor="#6a1b9a")

        ax3 = ax.twinx()
        ax3.spines["right"].set_position(("outward", 30))
        ax3.plot(x, rain["gauges"], color="#2e7d32", lw=0.8, ls="-", alpha=0.85,
                 label="GPCC gauges per Sahel land cell")
        ax3.set_ylim(0, max(1.0, float(np.nanmax(rain["gauges"])) * 1.2))
        ax3.set_ylabel("GPCC gauges per Sahel land cell", color="#2e7d32")
        ax3.tick_params(axis="y", labelcolor="#2e7d32")

        if handles is None:
            handles = [ax.get_legend_handles_labels(), ax2.get_legend_handles_labels(),
                       ax3.get_legend_handles_labels()]

    hs = sum((h for h, _ in handles), [])
    labs = sum((lb for _, lb in handles), [])
    fig.legend(hs, labs, fontsize=STY.FS_LEGEND, loc="upper center", bbox_to_anchor=(0.5, 1.0),
               ncol=3, frameon=False, columnspacing=1.2, handlelength=2.2)
    # The coordinate stays the window CENTRE (a half-integer: 1921-1944 is centred at 1932.5);
    # only the labels change, and they sit on real windows, every TICK_STEP-th one from the
    # first, so both ends of the record are labelled.
    ref = _series(rows, BASINS[0], "rain", "sahel")
    idx = range(0, len(ref["centre"]), TICK_STEP)
    axes[-1].set_xticks([ref["centre"][k] for k in idx])
    axes[-1].set_xticklabels([f"{ref['start'][k]}\u2013{ref['end'][k]}" for k in idx],
                             rotation=45, ha="right", rotation_mode="anchor")
    axes[-1].set_xlabel("24-year window")
    # No suptitle: what is compared, which observations are used and what the dashed lines
    # mark live only in the manuscript caption.
    fig.tight_layout(rect=(0, 0, 1, 0.95), h_pad=0.8)
    STY.save(fig, out_path, dpi=dpi)
    plt.close(fig)


# --------------------------------------------------------------------------- #
def figure_atl_maps(cfg, fields, sysmaps, args, out_path, dpi):
    """Observed ATL mode of 1942-1987 and 1993-2016 next to the lead-1 system composite."""
    import obs_window_similarity as mod

    obs = {}
    for y0, y1 in MAP_WINDOWS:
        cell = OW.observed_mode("ATL", y0, y1, cfg=cfg, sst_jas=fields["sst"],
                                precip_jas=fields["tp"],
                                n_permutations=args.n_permutations, seed=args.seed)
        obs[(y0, y1)] = {"sst": cell.sst_homog.sel(mode=1),
                         "rain": cell.precip_het.sel(mode=1),
                         "sst_sig": cell.sst_homog_sig.sel(mode=1),
                         "rain_sig": cell.precip_het_sig.sel(mode=1),
                         "scf": float(cell.scf[0]), "ruz": float(cell.r_uv[0])}

    comp = mod._composites(cfg, sysmaps, "ATL", [1], args.suffix, args.keep)[1]
    panels = [(f"observed {y0}\u2013{y1}", obs[(y0, y1)]) for y0, y1 in MAP_WINDOWS]
    panels.append((f"system composite, lead 1 (n={comp['n']})",
                   {"sst": comp["sst"], "rain": comp["rain"], "sst_sig": None,
                    "rain_sig": None, "scf": np.nan, "ruz": np.nan}))

    sst_dom = cfg["regression_domains"]["sst"]["ATL"]
    pcp_dom = cfg["regression_domains"]["precip"]["box"]
    vmax_s = max(float(np.nanmax(np.abs(p["sst"].values))) for _, p in panels)
    vmax_p = max(float(np.nanmax(np.abs(p["rain"].values))) for _, p in panels)
    vmax_s, vmax_p = MP.nice_round(vmax_s, 2), MP.nice_round(vmax_p, 2)

    # Column widths in proportion to each domain's aspect, so the two columns end up the
    # same height with no letterboxing (cartopy keeps the geographic aspect).
    fig = plt.figure(figsize=STY.size(STY.FULL_W, 125))
    gs = fig.add_gridspec(3, 2, height_ratios=[1, 1, 1], hspace=0.42, wspace=0.08,
                          width_ratios=[(sst_dom[1] - sst_dom[0]) / (sst_dom[3] - sst_dom[2]),
                                        (pcp_dom[1] - pcp_dom[0]) / (pcp_dom[3] - pcp_dom[2])])
    letters = "abcdef"
    m_s = m_p = None
    for i, (title, p) in enumerate(panels):
        ax1 = fig.add_subplot(gs[i, 0], projection=MP.PROJ)
        m_s = MP.plot_field(ax1, p["sst"], kind="sst", vmax=vmax_s)
        if p["sst_sig"] is not None:
            MP.stipple(ax1, p["sst_sig"], size=0.8, step=2)
        MP.region_box(ax1, cfg["regions"]["ATL"]["box"], ec="k", lw=0.8, ls="--")
        MP.make_map_ax(ax1, extent=sst_dom, labels_bottom=(i == 2))
        MP.panel_label(ax1, letters[i * 2])
        ax1.set_title(f"{title}\nhomogeneous SST", fontsize=STY.FS_LABEL)

        ax2 = fig.add_subplot(gs[i, 1], projection=MP.PROJ)
        m_p = MP.plot_field(ax2, p["rain"], kind="precip", vmax=vmax_p)
        if p["rain_sig"] is not None:
            MP.stipple(ax2, p["rain_sig"], size=0.8, step=2)
        MP.region_box(ax2, cfg["regions"]["SAHEL"]["box"], ec="k", lw=0.8, ls="--")
        MP.make_map_ax(ax2, extent=pcp_dom, labels_bottom=(i == 2), labels_left=False,
                       land=True)
        MP.panel_label(ax2, letters[i * 2 + 1])
        # SCF as a percentage, as in Fig. 2 ("SCF = 97%"); rUZ is left as it was.
        note = ("" if not np.isfinite(p["scf"])
                else f" (SCF {100 * p['scf']:.0f}%, rUZ {p['ruz']:+.2f})")
        ax2.set_title(f"{title}\nrainfall footprint{note}", fontsize=STY.FS_LABEL)

    MP.shared_colorbar(fig, m_s, [fig.axes[0], fig.axes[2], fig.axes[4]],
                       label="SST regressed on U (°C per s.d.)", decimals=2)
    MP.shared_colorbar(fig, m_p, [fig.axes[1], fig.axes[3], fig.axes[5]],
                       label="standardised rainfall regressed on U (per s.d.)", decimals=2)
    # No suptitle: the figure number and what it compares live only in the caption.
    STY.save(fig, out_path, dpi=dpi)
    plt.close(fig)


# --------------------------------------------------------------------------- #
def make_figures(cfg, fields, sysmaps, args) -> None:
    STY.apply()
    out_dir = MP.figure_dir(args)
    rows = _read_windows(cfg)
    figure_sliding(cfg, rows, out_dir / "figS18_footprint_similarity_sliding.png", args.dpi)
    figure_atl_maps(cfg, fields, sysmaps, args, out_dir / "figS19_atl_mode_windows_maps.png",
                    args.dpi)


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__,
                            formatter_class=argparse.RawDescriptionHelpFormatter).parse_args()
    raise SystemExit("This module is imported by obs_window_similarity.py. Run "
                     "`python scripts/obs_window_similarity.py --stage figures` instead.")
