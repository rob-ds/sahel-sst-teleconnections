#!/usr/bin/env python
"""Fig S13 (supplement) — mechanism of the SYSTEMS (multi-model mean), MIRROR of F3.

Like F3 (observed mechanism, ERA5) but with the **one-model-one-vote composite of the systems that
pass the SST gate** at the representative lead: each system regresses its circulation field on its
OWN U(mode 1), and the average is taken across systems. Stippling = **sign agreement ≥ 2/3** of the
systems (multi-model analogue of the obs permutation significance).

Layout identical to F3 (paired obs↔systems reading): row 1 = PAC χ₂₀₀ (Walker, wide); row 2 =
[PAC local −∇·(qv)₈₅₀ | ATL | MED] with quiver of the uvq₈₅₀ flux on ATL/MED (scale common to both
panels + reference arrow, as in F3; `MP.quiver_field`/`MP.quiver_key`).

Usage:
    python scripts/34_systems_mechanism.py            # lead 1, gate-passers
    python scripts/34_systems_mechanism.py --lead 2 --detrend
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
import matplotlib.ticker as mticker
from cartopy.mpl.gridliner import Gridliner

from sahelsst import config as C
from sahelsst.analysis import screening as SC
from sahelsst.analysis import mca_teleconnection as MT
from sahelsst.analysis import mechanism as ME
from sahelsst.plotting import maps as MP
from sahelsst.plotting import style as STY

CHI_CMAP = "RdBu_r"
MOIST_CMAP = "BrBG"
PCTL = 96
AGREE = 2 / 3                       # sign-agreement threshold for stippling


def _pvmax(da):
    v = float(np.nanpercentile(np.abs(da.values), PCTL))
    return v if v > 0 else 1.0


def _mmm(pats):
    """One-model-one-vote mean + sign-agreement fraction (over systems with data)."""
    stk = xr.concat(pats, dim="sys")
    mean = stk.mean("sys", skipna=True)
    n = stk.notnull().sum("sys")
    agree = (np.sign(stk) == np.sign(mean)).where(stk.notnull()).sum("sys") / n.where(n > 0)
    return mean, agree


def _stipple_agree(ax, mean, agree, size):
    MP.stipple(ax, mean.where(agree >= AGREE), size=size, step=2)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--lead", type=int, default=1)
    ap.add_argument("--detrend", action="store_true")
    MP.add_output_args(ap, STY.DPI)
    args = ap.parse_args()
    STY.apply()
    cfg = C.load_config()
    suffix = "_detrend" if args.detrend else ""
    box = lambda b, lo: ME._sector(cfg, b, local=lo)[0]

    met = list(csv.DictReader(open(C.data_dir("interim", cfg) / "metrics" / f"metrics{suffix}.csv")))
    gate = {b: sorted({r["system"] for r in met if r["basin"] == b
                       and int(r["lead"]) == args.lead and r["acc_passes"] == "True"})
            for b in ("PAC", "ATL", "MED")}

    def _scal_pats(systems, name, b, local):
        """Patterns (lat,lon) per system for a scalar field; skips systems lacking the variable."""
        pats = []
        for s in systems:
            if ME.missing_vars(s, args.lead, b, cfg, local=local):
                continue
            try:
                sst_s = SC.load_sst(s, args.lead, cfg); pcp_s = MT.load_precip(s, args.lead, cfg)
                yrs, u = ME.mode1_u(sst_s, pcp_s, cfg, b, detrend=args.detrend)
                p = ME.regress_on_u(ME.build_field(name, ME._source(s, args.lead, cfg)),
                                    u, yrs, box(b, local), detrend=args.detrend)
                pats.append(p)
            except Exception as e:                          # var missing / level masked
                print(f"  skip {s} {b} {name}: {e}")
        return pats

    def _vec_pats(systems, name, b):
        """Patterns (px,py) per system for a vector field (uvq850)."""
        pxs, pys = [], []
        for s in systems:
            if ME.missing_vars(s, args.lead, b, cfg, local=False):
                continue
            try:
                sst_s = SC.load_sst(s, args.lead, cfg); pcp_s = MT.load_precip(s, args.lead, cfg)
                yrs, u = ME.mode1_u(sst_s, pcp_s, cfg, b, detrend=args.detrend)
                fx, fy = ME.build_field(name, ME._source(s, args.lead, cfg))
                pxs.append(ME.regress_on_u(fx, u, yrs, box(b, False), detrend=args.detrend))
                pys.append(ME.regress_on_u(fy, u, yrs, box(b, False), detrend=args.detrend))
            except Exception as e:
                print(f"  skip {s} {b} {name}: {e}")
        return pxs, pys

    # --- composites (n = no. of systems ACTUALLY averaged per panel; moisture excludes no-q850) ---
    chi_pats = _scal_pats(gate["PAC"], "vpot200", "PAC", False)
    chi_m, chi_a = _mmm(chi_pats); n_chi = len(chi_pats)
    mfcP_pats = _scal_pats(gate["PAC"], "mfc850", "PAC", True)
    mfcP_m, mfcP_a = _mmm(mfcP_pats); n_mfcP = len(mfcP_pats)
    wet = {}
    for b in ("ATL", "MED"):
        mp = _scal_pats(gate[b], "mfc850", b, False); m, a = _mmm(mp)
        pxs, pys = _vec_pats(gate[b], "uvq850", b)
        wet[b] = dict(m=m, a=a, px=_mmm(pxs)[0], py=_mmm(pys)[0], n=len(mp))

    chi_vmax = float(np.ceil(_pvmax(chi_m * 1e-6)))
    MFC_VMAX = 1.0
    CHI_LAB = r"$\chi_{200}$  ($\times10^{6}$ m$^2$ s$^{-1}$ per $\sigma$ of U)"
    MFC_LAB = r"$-\nabla\!\cdot(q\mathbf{V})_{850}$  ($\times10^{-8}$ kg kg$^{-1}$ s$^{-1}$ per $\sigma$ of U)"

    # arrows (c, d): COMMON scale for both panels + reference arrow (round value ≈ 0.8 of the
    # joint maximum; units of the qV flux: kg kg⁻¹ m s⁻¹ per σ of U, like the colorbar)
    qmag = {b: float(np.nanmax(np.hypot(wet[b]["px"].values, wet[b]["py"].values)))
            for b in ("ATL", "MED")}
    QSCALE = max(qmag.values()) * 15
    QREF = MP.nice_round(0.8 * max(qmag.values()))
    QLAB = rf"{QREF * 1e3:g}$\times10^{{-3}}$" + "\n" + r"kg kg$^{-1}$ m s$^{-1}$"
    QLOC = {"ATL": "lower right", "MED": "lower left"}   # corners that do not cross the local box
    print(f"quiver |qV|max ATL={qmag['ATL']:.3e} MED={qmag['MED']:.3e} -> ref={QREF:.3e}")

    asp = lambda bx: (bx[1] - bx[0]) / (bx[3] - bx[2])
    bxs = [box("PAC", True), box("ATL", False), box("MED", False)]

    # same layout as F3 (15_); less space between the rows, which carry no titles here
    fig = plt.figure(figsize=STY.size(STY.FULL_W, 88))
    gs = fig.add_gridspec(2, 1, height_ratios=[0.85, 1.3], hspace=0.12)
    gtop = gs[0].subgridspec(2, 1, height_ratios=[1, 0.08], hspace=0.62)
    gbot = gs[1].subgridspec(2, 3, height_ratios=[1, 0.05],
                             width_ratios=[asp(bx) for bx in bxs], hspace=0.04, wspace=0.14)

    # (a) PAC large-scale χ₂₀₀ — multi-model composite
    axP = fig.add_subplot(gtop[0], projection=MP.PROJ)
    mP = MP.plot_field(axP, chi_m * 1e-6, kind="msl", cmap=CHI_CMAP, vmax=chi_vmax)
    _stipple_agree(axP, chi_m * 1e-6, chi_a, size=0.5)
    MP.make_map_ax(axP, extent=box("PAC", False))
    MP.panel_label(axP, "a")
    caxP = fig.add_subplot(gtop[1]); MP._noop = None
    p = caxP.get_position(); caxP.set_position([p.x0 + p.width * 0.275, p.y0, p.width * 0.45, p.height])
    cbP = fig.colorbar(mP, cax=caxP, orientation="horizontal")
    cbP.set_label(CHI_LAB, fontsize=STY.FS_LABEL); MP.fmt_cbar(cbP, decimals=1)
    cbP.ax.tick_params(labelsize=STY.FS_TICK, width=STY.LW_FRAME, length=2)
    cbP.outline.set_linewidth(STY.LW_FRAME)

    # (b) PAC local | (c) ATL | (d) MED — −∇·(qV)₈₅₀ + flux quiver on ATL/MED
    # No in-image titles: what each panel shows, and over how many systems, lives in the
    # caption (the counts are printed below, which is where they are copied from).
    mM = None
    for c, (b, bx) in enumerate(zip(("PAC", "ATL", "MED"), bxs)):
        ax = fig.add_subplot(gbot[0, c], projection=MP.PROJ)
        mean = (mfcP_m if b == "PAC" else wet[b]["m"]) * 1e8
        agr = mfcP_a if b == "PAC" else wet[b]["a"]
        mM = MP.plot_field(ax, mean, kind="precip", cmap=MOIST_CMAP, vmax=MFC_VMAX)
        _stipple_agree(ax, mean, agr, size=0.4)
        if b != "PAC":
            Q, _ = MP.quiver_field(ax, wet[b]["px"], wet[b]["py"], step=2, scale=QSCALE,
                                    width=0.005)
            MP.quiver_key(ax, Q, QREF, QLAB, scale=QSCALE, loc=QLOC[b],
                          box_w=0.47, box_h=0.25)
            MP.region_box(ax, box(b, True), ec="k", lw=0.8, ls="--")
        MP.make_map_ax(ax, extent=bx, labels_left=(c == 0))
        if b == "ATL":   # 10° labels collide at print size: label every 20°, keep 10° lines (as F3)
            [g for g in ax.artists if isinstance(g, Gridliner)][-1].xlocator = mticker.FixedLocator([-40, -20, 0, 20])
            ax.gridlines(draw_labels=False, xlocs=range(-40, 31, 10), ylocs=[],
                         linewidth=STY.LW_GRID, color="0.6", alpha=0.6)
        MP.panel_label(ax, "bcd"[c])
    caxM = fig.add_subplot(gbot[1, :])
    p = caxM.get_position(); caxM.set_position([p.x0 + p.width * 0.275, p.y0, p.width * 0.45, p.height])
    cbM = fig.colorbar(mM, cax=caxM, orientation="horizontal", ticks=[-1, -0.5, 0, 0.5, 1])
    cbM.set_label(MFC_LAB, fontsize=STY.FS_LABEL)
    cbM.ax.tick_params(labelsize=STY.FS_TICK, width=STY.LW_FRAME, length=2)
    cbM.outline.set_linewidth(STY.LW_FRAME)

    print(f"systems averaged per panel (for the caption): (a) chi200 PAC n={n_chi}, "
          f"(b) mfc850 PAC local n={n_mfcP}, (c) ATL n={wet['ATL']['n']}, (d) MED n={wet['MED']['n']}")

    out = MP.figure_dir(args) / f"figS13_systems_mechanism{suffix}.png"
    STY.save(fig, out, dpi=args.dpi)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
