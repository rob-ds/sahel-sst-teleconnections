#!/usr/bin/env python
"""Mechanism COHERENCE scatter: LARGE-SCALE fidelity vs LOCAL fidelity.

Each point = (system, basin, lead). X = congruence of the LARGE-SCALE mechanism (the conduit
carrying the SST towards the Sahel), Y = congruence of the LOCAL mechanism (the response over
the Sahel). colour = basin, size = lead (convention: larger = less lag), 1:1 reference line.

Physical reading: do systems that reproduce the conduit also reproduce the local response?
Expected: PAC upper right (nails both signatures) and ATL/MED lower left (neither) → the two
signatures AGREE, and only PAC has the mechanism closed end to end.

PRIMARY = full signal; `--detrend` = attribution supplement.

Usage:
    python scripts/extra/12_scatter_coherence.py
    python scripts/extra/12_scatter_coherence.py --detrend
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from sahelsst import config as C
from sahelsst.analysis import mechanism as ME

BASINS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}
BMK = {"PAC": "o", "ATL": "s", "MED": "^"}
LSZ = {1: 130, 2: 80, 3: 45}                          # size = lead (larger = less lag)
# label of the variable of each scale per basin (for the footnote)
LARGE_VAR = {"PAC": "χ200", "ATL": "uvq850", "MED": "uvq850"}
LOCAL_VAR = {"PAC": "−∇·v₈₅₀", "ATL": "−∇·(qv)₈₅₀", "MED": "−∇·(qv)₈₅₀"}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--detrend", action="store_true")
    args = ap.parse_args()

    cfg = C.load_config()
    suffix = "_detrend" if args.detrend else ""
    mdir = C.data_dir("interim", cfg) / "metrics"
    comb = ME.combined_mechanism(cfg, detrend=args.detrend)
    # ACC gate (edge style) from metrics
    met = {(r["system"], r["basin"], r["lead"]): (r["acc_passes"] == "True")
           for r in csv.DictReader(open(mdir / f"metrics{suffix}.csv"))}

    ME.check_join(set(comb) & set(met), {f"metrics{suffix}": met, f"mechanism{suffix}": comb},
                  label=f"12 metrics x mechanism{suffix}")
    rows = [dict(basin=k[1], lead=int(k[2]), large=v["large"], local=v["local"],
                 passes=met.get(k, False)) for k, v in comb.items()]
    print(f"coherence: {len(rows)} cells (combined mechanism)")

    figd = C.repo_root() / "figures" / "diagnostic"; figd.mkdir(parents=True, exist_ok=True)
    filt = "detrend (attribution)" if args.detrend else "full signal (primary)"

    fig, ax = plt.subplots(figsize=(7.4, 7.0))
    ax.plot([-1, 1], [-1, 1], ls=":", color="0.6", lw=1.0, zorder=1)     # 1:1
    for r in rows:
        ax.scatter(r["large"], r["local"], c=COL[r["basin"]], marker=BMK[r["basin"]],
                   s=LSZ[r["lead"]], alpha=0.9 if r["passes"] else 0.35,
                   edgecolors="k" if r["passes"] else "none", linewidths=0.6, zorder=3)
    ax.axhline(0, color="grey", lw=.6); ax.axvline(0, color="grey", lw=.6)
    ax.set_xlim(-1, 1); ax.set_ylim(-1, 1); ax.set_aspect("equal")
    ax.set_xlabel("LARGE-SCALE mechanism fidelity (congruence)")
    ax.set_ylabel("LOCAL mechanism fidelity (congruence)")
    ax.set_title(f"Mechanism coherence: large scale vs local — {filt}", fontsize=11)
    # "closed mechanism" quadrant (both signatures high)
    ax.annotate("closed mechanism\n(both signatures)", xy=(0.62, 0.62), fontsize=8.5,
                color="0.3", ha="center")
    leg = ([Line2D([], [], marker=BMK[b], color=COL[b], ls="",
                   label=f"{b}  ({LARGE_VAR[b]} / {LOCAL_VAR[b]})") for b in BASINS] +
           [Line2D([], [], marker="o", color="0.5", ls="", ms=np.sqrt(LSZ[l]),
                   label=f"lead {l}") for l in (1, 2, 3)] +
           [Line2D([], [], marker="o", mfc="0.6", mec="k", ls="", label="passes ACC gate")])
    ax.legend(handles=leg, fontsize=7.5, loc="lower right", framealpha=0.95,
              title="basin (large scale / local)")
    out = figd / f"scatter_coherence{suffix}.png"
    fig.savefig(out, dpi=130, bbox_inches="tight")
    print(f"OK -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
