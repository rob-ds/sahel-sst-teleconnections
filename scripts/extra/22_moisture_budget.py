#!/usr/bin/env python
"""Moisture-budget decomposition of the LOCAL flux convergence fidelity (Held&Soden06/Seager10).

The local mechanism signature is mfc850 = −∇·(qV)′. Decomposed (regressed on U(mode1), obs↔system
congruence per basin/system):
  −∇·(qV)′ = −∇·(V̄·δq) [thermodynamic] − ∇·(q̄·δV) [dynamic] − ∇·(δV·δq) [transient/eddy]
4 panels (total + 3 terms). Answers: which term sustains (or breaks) the local-convergence fidelity?
Needs the climatological mean state (03d). PAC included (its local signature is also mfc850).

Uso:
    python scripts/extra/22_moisture_budget.py            # lead 1
    python scripts/extra/22_moisture_budget.py --lead 1 --detrend
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from sahelsst import config as C
from sahelsst.analysis import screening as SC
from sahelsst.analysis import mca_teleconnection as MT
from sahelsst.analysis import mechanism as ME

BASINS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}
TERMS = [("mfc850", "total  −∇·(qV)′"), ("mfc_thermo", "thermodynamic  −∇·(V̄·δq)"),
         ("mfc_dynamic", "dynamic  −∇·(q̄·δV)"), ("mfc_transient", "transient  −∇·(δV·δq)")]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--lead", type=int, default=1)
    ap.add_argument("--detrend", action="store_true")
    args = ap.parse_args()
    cfg = C.load_config(); det = args.detrend
    sst_obs = SC.load_obs_sst(cfg); pcp_obs = MT.load_obs_precip(cfg)
    systems = SC.list_systems(cfg)

    # D[field][basin] = list of congruences per system
    D = {f: {b: [] for b in BASINS} for f, _ in TERMS}
    obs_cache = {}
    for b in BASINS:
        box = ME._sector(cfg, b, local=True)[0]
        for f, _ in TERMS:
            obs_cache[(b, f)] = ME.source_patterns("obs", b, args.lead, cfg=cfg, sst_da=sst_obs,
                                                    precip_da=pcp_obs, detrend=det, fields=[f], box=box)
    for s in systems:
        sst_s = pcp_s = None
        for b in BASINS:
            box = ME._sector(cfg, b, local=True)[0]
            for f, _ in TERMS:
                try:
                    if sst_s is None:
                        sst_s = SC.load_sst(s, args.lead, cfg); pcp_s = MT.load_precip(s, args.lead, cfg)
                    sp = ME.source_patterns(s, b, args.lead, cfg=cfg, sst_da=sst_s, precip_da=pcp_s,
                                            detrend=det, fields=[f], box=box)
                    D[f][b].append(ME.compare_patterns(obs_cache[(b, f)], sp, [f])["mech_congruence"])
                except Exception:
                    pass   # system lacks the variables (e.g. ncep without q850) → out of budget

    # ---- figure: 4 panels (total + 3 terms), box plot per basin ----
    fig, axes = plt.subplots(1, 4, figsize=(16, 4.6), sharey=True)
    x = np.arange(len(BASINS))
    for ax, (f, lab) in zip(axes, TERMS):
        data = [np.array(D[f][b]) for b in BASINS]
        bp = ax.boxplot(data, positions=x, widths=0.55, patch_artist=True,
                        medianprops=dict(color="0.15", lw=1.6),
                        whiskerprops=dict(color="0.4"), capprops=dict(color="0.4"),
                        flierprops=dict(marker="o", ms=4, mfc="0.3", mec="none", alpha=0.6))
        for patch, b in zip(bp["boxes"], BASINS):
            patch.set_facecolor(COL[b]); patch.set_alpha(0.6); patch.set_edgecolor("0.3")
        ax.axhline(0, color="grey", lw=.7, zorder=0)
        ax.set_xticks(x); ax.set_xticklabels(BASINS, fontsize=10, fontweight="bold")
        for i, b in enumerate(BASINS):
            ax.get_xticklabels()[i].set_color(COL[b])
        ax.set_xlim(-0.6, len(BASINS) - 0.4)
        ax.set_ylim(-1, 1); ax.set_title(lab, fontsize=10)
    axes[0].set_ylabel("congruence across systems")
    filt = "detrended" if det else "full signal"
    fig.suptitle(f"Moisture-budget decomposition of the local convergence fidelity (−∇·(qV)′) — "
                 f"lead {args.lead}, {filt}", fontsize=12)
    suffix = "_detrend" if det else ""
    out = C.repo_root() / "figures" / "diagnostic" / f"fig_moisture_budget_L{args.lead}{suffix}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=130, bbox_inches="tight")
    print(f"OK -> {out}")
    for f, lab in TERMS:
        print(f"  {lab}: " + " · ".join(
            f"{b} {np.median(D[f][b]):+.2f} (n={len(D[f][b])})" for b in BASINS))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
