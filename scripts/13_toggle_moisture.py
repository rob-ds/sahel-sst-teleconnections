#!/usr/bin/env python
"""S4 (supplementary) — failure attribution in the moist basins (ATL/MED): dynamics or moisture?

For the moisture-transport basins (ATL, MED), over their large-scale box, decomposes the
moisture flux fidelity into its two factors by regressing on U (obs↔system):
  - uv₈₅₀   = low-level wind (dynamics, no q)
  - q₈₅₀    = specific humidity (thermodynamics)
  - uvq₈₅₀  = moisture flux (with q) = the large-scale diagnostic
Two panels:
  (a) scatter per cell: WIND vs FLUX congruence (below 1:1 = adding q DEGRADES).
  (b) bars per basin: median congruence of wind | moisture | flux → the flux INHERITS the
      moisture failure while the wind is reproduced. = attribution to thermodynamics.

Output: data/interim/metrics/toggle_moisture{,_detrend}.csv +
figS4_moisture_attribution{,_detrend}.png.

Usage:
    python scripts/13_toggle_moisture.py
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
from sahelsst.analysis import mechanism as ME

BASINS = ("ATL", "MED")
COL = {"ATL": "#3a7ca5", "MED": "#e3a008"}
BMK = {"ATL": "s", "MED": "^"}
LSZ = {1: 110, 2: 60, 3: 30}
FIELDS = ["uvq850", "uv850", "q850"]          # flux / wind / moisture
# factors for panel (b): (key, label, colour)
FACTORS = [("uv850", "wind uv₈₅₀ (dynamics)", "#3a8a5a"),
           ("q850", "moisture q₈₅₀", "#a6611a"),
           ("uvq850", "flux uvq₈₅₀ (with q)", "0.45")]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--detrend", action="store_true")
    ap.add_argument("--systems", nargs="*", default=None)
    args = ap.parse_args()

    cfg = C.load_config()
    suffix = "_detrend" if args.detrend else ""
    out_dir = C.data_dir("interim", cfg) / "metrics"; out_dir.mkdir(parents=True, exist_ok=True)
    systems = args.systems or SC.list_systems(cfg)
    leads = tuple(cfg["forecast"]["analysis_leads"])
    sst_obs = SC.load_obs_sst(cfg); pcp_obs = MT.load_obs_precip(cfg)

    obs = {b: {f: ME.source_patterns("obs", b, leads[0], cfg=cfg, sst_da=sst_obs,
                                     precip_da=pcp_obs, detrend=args.detrend, fields=[f])
               for f in FIELDS} for b in BASINS}
    print(f"moisture attribution | detrend={args.detrend} | "
          f"{len(systems)}×{len(BASINS)}×{len(leads)}")

    rows = []
    for system in systems:
        for lead in leads:
            for basin in BASINS:
                if ME.missing_vars(system, lead, basin, cfg):   # uvq850/q850 need q850
                    continue
                sst_s = SC.load_sst(system, lead, cfg); pcp_s = MT.load_precip(system, lead, cfg)
                row = dict(system=system, basin=basin, lead=lead)
                for f in FIELDS:
                    sp = ME.source_patterns(system, basin, lead, cfg=cfg, sst_da=sst_s,
                                            precip_da=pcp_s, detrend=args.detrend, fields=[f])
                    row[f] = ME.compare_patterns(obs[basin][f], sp, [f])["mech_congruence"]
                rows.append(row)
        print(f"  {system:<16} done")

    with open(out_dir / f"toggle_moisture{suffix}.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    for b in BASINS:
        sub = [r for r in rows if r["basin"] == b]
        md = {f: np.median([r[f] for r in sub]) for f in FIELDS}
        print(f"  {b}: wind={md['uv850']:+.2f} moisture={md['q850']:+.2f} flux={md['uvq850']:+.2f}")

    # --------- 2-panel figure ---------
    filt = "detrend (attribution)" if args.detrend else "full signal (primary)"
    fig, (axa, axb) = plt.subplots(1, 2, figsize=(13.5, 6.0))

    # (a) wind vs flux scatter (below 1:1 = q degrades)
    axa.plot([-1, 1], [-1, 1], ls=":", color="0.6", lw=1.0)
    for r in rows:
        axa.scatter(r["uv850"], r["uvq850"], c=COL[r["basin"]], marker=BMK[r["basin"]],
                    s=LSZ[r["lead"]], alpha=0.8, edgecolors="0.3", linewidths=0.4, zorder=3)
    axa.axhline(0, color="grey", lw=.6); axa.axvline(0, color="grey", lw=.6)
    axa.set_xlim(-1, 1); axa.set_ylim(-1, 1); axa.set_aspect("equal")
    axa.set_xlabel("WIND uv₈₅₀ congruence (dynamics, no q)")
    axa.set_ylabel("FLUX uvq₈₅₀ congruence (with q)")
    axa.set_title("(a) per cell: wind vs flux", fontsize=11)
    axa.annotate("below 1:1:\nadding q DEGRADES\n→ moisture fails", xy=(0.5, -0.6),
                 fontsize=8.5, color="0.3", ha="center")
    lega = ([Line2D([], [], marker=BMK[b], color=COL[b], ls="", label=b) for b in BASINS] +
            [Line2D([], [], marker="o", color="0.5", ls="", ms=np.sqrt(LSZ[l]) * 0.7,
                    label=f"lead {l}") for l in (1, 2, 3)])
    axa.legend(handles=lega, fontsize=7.5, loc="upper left")

    # (b) decomposition bars wind|moisture|flux per basin
    x = np.arange(len(BASINS)); width = 0.26
    rng = np.random.default_rng(0)
    for fi, (fk, flab, fc) in enumerate(FACTORS):
        med = [np.median([r[fk] for r in rows if r["basin"] == b]) for b in BASINS]
        axb.bar(x + (fi - 1) * width, med, width, color=fc, label=flab, zorder=2,
                edgecolor="0.3", linewidth=0.5)
        for bi, b in enumerate(BASINS):                       # individual cells (spread)
            pts = [r[fk] for r in rows if r["basin"] == b]
            xj = x[bi] + (fi - 1) * width + rng.uniform(-0.06, 0.06, len(pts))
            axb.scatter(xj, pts, s=5, color="0.25", alpha=0.30, zorder=3, linewidths=0)
    axb.axhline(0, color="grey", lw=.7)
    axb.set_xticks(x); axb.set_xticklabels(BASINS, fontsize=11, fontweight="bold")
    for bi, b in enumerate(BASINS):
        axb.get_xticklabels()[bi].set_color(COL[b])
    axb.set_ylim(-0.6, 1.0)
    axb.set_ylabel("congruence (median + cells)")
    axb.set_title("(b) flux decomposition: wind vs moisture", fontsize=11)
    axb.legend(fontsize=8, loc="upper right")

    fig.suptitle(f"S4 — attribution of the ATL/MED failure: wind is reproduced, MOISTURE is not — "
                 f"{filt}", fontsize=12)
    out = C.repo_root() / "figures" / "diagnostic" / f"figS4_moisture_attribution{suffix}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=130, bbox_inches="tight")
    print(f"OK -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
