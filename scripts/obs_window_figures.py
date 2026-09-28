#!/usr/bin/env python
"""Figures S19 and S20 of the sliding-observed-window experiment (see `obs_window_similarity.py`).

Both are written to `figures/diagnostic/`, named by manuscript number; the number lives only
in the PNG filename and in the caption, never inside the image:

  figS19_footprint_similarity_sliding.png -- per basin, the median rainfall-footprint
      similarity of the system x lead cells against each observed window, with the
      10th-90th percentile band across cells, the SST-map similarity as a second line, the
      observed rUZ of the window and the GPCC gauge density on secondary axes, and the two
      fixed windows shaded.

  figS20_atl_mode_windows_maps.png -- the observed ATL homogeneous SST map and rainfall
      footprint for 1942-1987 and for 1993-2016, next to the multi-model composite at
      lead 1, on common colour scales.
"""
from __future__ import annotations

import csv
from collections import defaultdict

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from sahelsst import config as C
from sahelsst.plotting import maps as MP
from sahelsst.analysis import obs_windows as OW

BASINS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}
SHADED = ((1942, 1964), (1965, 1987))
MAP_WINDOWS = ((1942, 1987), (1993, 2016))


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
        median=np.array([np.nanmedian(v) for v in vals]),
        p10=np.array([np.nanpercentile(v, 10) for v in vals]),
        p90=np.array([np.nanpercentile(v, 90) for v in vals]),
        ruz=np.array([meta[s]["obs_ruz"] for s in starts]),
        scf=np.array([meta[s]["obs_scf"] for s in starts]),
        gauges=np.array([meta[s]["gauges_sahel"] for s in starts]),
        n_cells=len(vals[0]) if vals else 0,
    )


def figure_sliding(cfg, rows, out_path):
    """Three panels, one per basin, against the window centre year.

    The rainfall footprint carries the manuscript's two facets: the RESPONSE (congruence over
    the Sahel box, with the across-cell band) and the STRUCTURE (centred pattern correlation
    over West Africa, where the Guinea-Sahel dipole lives). The SST map is the third line, so
    a shift in the predictor pattern can be told apart from a shift in the rainfall response.
    """
    fig, axes = plt.subplots(len(BASINS), 1, figsize=(12, 11.5), sharex=True)
    handles = None
    for i, (ax, basin) in enumerate(zip(axes, BASINS)):
        rain = _series(rows, basin, "rain", "sahel")
        struct = _series(rows, basin, "rain", "west_africa", metric="pattern_corr")
        sst = _series(rows, basin, "sst", "mca_box")
        x = rain["centre"]

        # Shade the years each fixed window spans; the dashed line is that window's own
        # centre, i.e. where it sits on this axis.
        for y0, y1 in SHADED:
            ax.axvspan(y0, y1, color="0.91", zorder=0)
            ax.axvline((y0 + y1) / 2, color="0.45", lw=1.0, ls=(0, (6, 3)), zorder=1)
        ax.axhline(0, color="0.5", lw=0.8)

        ax.fill_between(x, rain["p10"], rain["p90"], color=COL[basin], alpha=0.18, lw=0,
                        label=f"10th-90th percentile across the {rain['n_cells']} cells")
        ax.plot(x, rain["median"], color=COL[basin], lw=2.4,
                label="rainfall footprint at the Sahel box")
        ax.plot(x, struct["median"], color=COL[basin], lw=1.5, ls=(0, (4, 1.5)),
                label="footprint structure over West Africa")
        ax.plot(x, sst["median"], color="0.15", lw=1.4, ls=(0, (1, 1.2)),
                label="SST map over the MCA domain")
        ax.set_ylim(-1.05, 1.05)
        ax.set_ylabel("similarity to the observed mode\nof that window", fontsize=9)
        # letra de panel en el estilo de las demás suplementarias; el nombre de la cuenca va
        # justo a su derecha, en el mismo renglón.
        MP.panel_label(ax, "abc"[i])
        ax.text(0.062, 0.95, basin, transform=ax.transAxes, fontsize=14, fontweight="bold",
                color=COL[basin], va="top", ha="left")

        ax2 = ax.twinx()
        ax2.plot(x, rain["ruz"], color="#6a1b9a", lw=1.5, ls="-", alpha=0.85,
                 label="observed rUZ of the window")
        ax2.set_ylim(0, 1.0)
        ax2.set_ylabel("observed rUZ", fontsize=9, color="#6a1b9a")
        ax2.tick_params(axis="y", labelcolor="#6a1b9a", labelsize=8)

        ax3 = ax.twinx()
        ax3.spines["right"].set_position(("outward", 46))
        ax3.plot(x, rain["gauges"], color="#2e7d32", lw=1.4, ls="-", alpha=0.85,
                 label="GPCC gauges per Sahel land cell")
        ax3.set_ylim(0, max(1.0, float(np.nanmax(rain["gauges"])) * 1.2))
        ax3.set_ylabel("GPCC gauges per Sahel land cell", fontsize=9, color="#2e7d32")
        ax3.tick_params(axis="y", labelcolor="#2e7d32", labelsize=8)

        if handles is None:
            handles = [ax.get_legend_handles_labels(), ax2.get_legend_handles_labels(),
                       ax3.get_legend_handles_labels()]

    hs = sum((h for h, _ in handles), [])
    labs = sum((lb for _, lb in handles), [])
    fig.legend(hs, labs, fontsize=8.5, loc="upper center", bbox_to_anchor=(0.5, 0.995),
               ncol=3, framealpha=0.95)
    axes[-1].set_xlabel("window centre year  (24-year windows: 1921-1944 ... 1993-2016)")
    # sin suptitle: qué se compara, las observaciones usadas y el significado del sombreado
    # viven solo en el caption del manuscrito.
    fig.tight_layout(rect=(0, 0, 1, 0.945))
    fig.savefig(out_path, dpi=140, bbox_inches="tight")
    plt.close(fig)
    print(f"OK -> {out_path}")


# --------------------------------------------------------------------------- #
def figure_atl_maps(cfg, fields, sysmaps, args, out_path):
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
    panels = [(f"observed {y0}-{y1}", obs[(y0, y1)]) for y0, y1 in MAP_WINDOWS]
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
    fig = plt.figure(figsize=(13.5, 9.5))
    gs = fig.add_gridspec(3, 2, height_ratios=[1, 1, 1], hspace=0.22, wspace=0.10,
                          width_ratios=[(sst_dom[1] - sst_dom[0]) / (sst_dom[3] - sst_dom[2]),
                                        (pcp_dom[1] - pcp_dom[0]) / (pcp_dom[3] - pcp_dom[2])])
    letters = "abcdef"
    m_s = m_p = None
    for i, (title, p) in enumerate(panels):
        ax1 = fig.add_subplot(gs[i, 0], projection=MP.PROJ)
        m_s = MP.plot_field(ax1, p["sst"], kind="sst", vmax=vmax_s)
        if p["sst_sig"] is not None:
            MP.stipple(ax1, p["sst_sig"], size=4, step=2)
        MP.region_box(ax1, cfg["regions"]["ATL"]["box"], ec="k", lw=1.6, ls="--")
        MP.make_map_ax(ax1, extent=sst_dom, labels_bottom=(i == 2), label_size=9)
        MP.panel_label(ax1, letters[i * 2])
        ax1.set_title(f"{title}, homogeneous SST", fontsize=10)

        ax2 = fig.add_subplot(gs[i, 1], projection=MP.PROJ)
        m_p = MP.plot_field(ax2, p["rain"], kind="precip", vmax=vmax_p)
        if p["rain_sig"] is not None:
            MP.stipple(ax2, p["rain_sig"], size=4, step=2)
        MP.region_box(ax2, cfg["regions"]["SAHEL"]["box"], ec="k", lw=1.6, ls="--")
        MP.make_map_ax(ax2, extent=pcp_dom, labels_bottom=(i == 2), labels_left=False,
                       label_size=9, land=True)
        MP.panel_label(ax2, letters[i * 2 + 1])
        # SCF en porcentaje, como en la Fig. 1 ("SCF = 97%"); rUZ se deja como estaba.
        note = ("" if not np.isfinite(p["scf"])
                else f"  (SCF {100 * p['scf']:.0f}%, rUZ {p['ruz']:+.2f})")
        ax2.set_title(f"{title}, rainfall footprint{note}", fontsize=10)

    MP.shared_colorbar(fig, m_s, [fig.axes[0], fig.axes[2], fig.axes[4]],
                       label="SST regressed on U (°C per s.d.)", decimals=2)
    MP.shared_colorbar(fig, m_p, [fig.axes[1], fig.axes[3], fig.axes[5]],
                       label="standardised rainfall regressed on U (per s.d.)", decimals=2)
    # sin suptitle: el número de figura y qué compara viven solo en el caption.
    fig.savefig(out_path, dpi=140, bbox_inches="tight")
    plt.close(fig)
    print(f"OK -> {out_path}")


# --------------------------------------------------------------------------- #
def make_figures(cfg, fields, sysmaps, args) -> None:
    out_dir = C.data_dir("figures", cfg) / "diagnostic"
    out_dir.mkdir(parents=True, exist_ok=True)
    rows = _read_windows(cfg)
    figure_sliding(cfg, rows, out_dir / "figS19_footprint_similarity_sliding.png")
    figure_atl_maps(cfg, fields, sysmaps, args, out_dir / "figS20_atl_mode_windows_maps.png")
