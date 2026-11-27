#!/usr/bin/env python
"""F3 (manuscript) — OBSERVED mechanism (ERA5), two signatures per basin, regressed on U(mode 1).

The TWO signatures of each teleconnection, with significance (permutation+FDR) on scalars:
- **PAC** (dynamical pathway): pan-tropical χ₂₀₀ (Walker) + panel of −∇·(qv)₈₅₀ (mfc850, local
  signature UNIFIED across the three basins on 2026-06-22; mass −∇·v₈₅₀ = supplementary robustness).
- **ATL/MED** (moist pathway): quiver of the uvq₈₅₀ flux + shading of −∇·(qv)₈₅₀ (convergence);
  local metric box dashed. Arrows with a COMMON scale for (c) and (d) and a reference arrow
  (`MP.quiver_key`, 2026-09-11; previously each panel scaled to its own maximum, no reference).

Layout: row 1 = [PAC χ₂₀₀ (wide) | PAC −∇·(qv)₈₅₀]; row 2 = [ATL | MED] (large).

Usage:
    python scripts/15_mechanism_obs.py            # full signal, with significance
    python scripts/15_mechanism_obs.py --detrend
    python scripts/15_mechanism_obs.py --no-sig   # no stippling (fast)
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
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

CHI_CMAP = "RdBu_r"     # χ₂₀₀ (upper-level dynamics)
MASS_CMAP = "PuOr"      # PAC local: −∇·(qv)₈₅₀ (mfc850, unif. 2026-06-22), own colormap (≠ ATL/MED)
MOIST_CMAP = "BrBG"     # ATL/MED: MOISTURE convergence (green=converges)
PCTL = 96               # percentile for vmax (contrast robust to outliers)


def _scalar(name, box, u, yrs, src, sig, nperm, detrend):
    r = ME.regress_on_u(ME.build_field(name, src), u, yrs, box, sig=sig, n_permutations=nperm,
                        detrend=detrend)
    return r if sig else (r, None)


def _vector(name, box, u, yrs, src, detrend):
    fx, fy = ME.build_field(name, src)
    return (ME.regress_on_u(fx, u, yrs, box, detrend=detrend),
            ME.regress_on_u(fy, u, yrs, box, detrend=detrend))


def _pvmax(da):
    v = float(np.nanpercentile(np.abs(da.values), PCTL))
    return v if v > 0 else 1.0


def _hcbar(fig, m, ax, label, **kw):
    cb = fig.colorbar(m, ax=ax, orientation="horizontal",
                      fraction=kw.get("fraction", 0.05), pad=kw.get("pad", 0.1))
    cb.set_label(label, size=STY.FS_LABEL); cb.ax.tick_params(labelsize=STY.FS_TICK)
    MP.fmt_cbar(cb, decimals=1); return cb


def _cbar_center(cax, frac=0.5):
    """Narrow the colorbar to `frac` of its width and centre it horizontally."""
    p = cax.get_position()
    w = p.width * frac
    cax.set_position([p.x0 + (p.width - w) / 2, p.y0, w, p.height])


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--detrend", action="store_true")
    ap.add_argument("--no-sig", action="store_true", help="no significance (fast)")
    ap.add_argument("--n-permutations", type=int, default=1000)   # uniform with the science path
    MP.add_output_args(ap, STY.DPI)
    args = ap.parse_args()
    STY.apply()
    sig = not args.no_sig

    cfg = C.load_config()
    sst = SC.load_obs_sst(cfg); pcp = MT.load_obs_precip(cfg)
    src = ME._source("obs", 0, cfg); nperm = args.n_permutations
    U = {b: ME.mode1_u(sst, pcp, cfg, b, detrend=args.detrend) for b in ("PAC", "ATL", "MED")}
    box = lambda b, lo: ME._sector(cfg, b, local=lo)[0]

    # --- patterns ---
    yP, uP = U["PAC"]
    chi, chi_s = _scalar("vpot200", box("PAC", False), uP, yP, src, sig, nperm, args.detrend)
    mfcP, mfcP_s = _scalar("mfc850", box("PAC", True), uP, yP, src, sig, nperm,
                             args.detrend)   # uniform local
    wet = {}
    for b in ("ATL", "MED"):
        yb, ub = U[b]
        mfc, mfc_s = _scalar("mfc850", box(b, False), ub, yb, src, sig, nperm, args.detrend)
        px, py = _vector("uvq850", box(b, False), ub, yb, src, args.detrend)
        wet[b] = dict(mfc=mfc, mfc_s=mfc_s, px=px, py=py)
    chi_vmax = float(np.ceil(_pvmax(chi * 1e-6)))
    MFC_VMAX = 1.0                                  # COMMON range −∇·(qV)₈₅₀ = -1..1 (×10⁻⁸)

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

    # bottom row (b,c,d): column width ∝ domain aspect -> equal heights with NO
    # distortion OR gaps (true geography, extent not expanded)
    asp = lambda bx: (bx[1] - bx[0]) / (bx[3] - bx[2])
    bxs = [box("PAC", True), box("ATL", False), box("MED", False)]

    fig = plt.figure(figsize=STY.size(STY.FULL_W, 92))
    gs = fig.add_gridspec(2, 1, height_ratios=[0.85, 1.3], hspace=0.22)
    gtop = gs[0].subgridspec(2, 1, height_ratios=[1, 0.08], hspace=0.62)
    gbot = gs[1].subgridspec(2, 3, height_ratios=[1, 0.05],
                             width_ratios=[asp(bx) for bx in bxs], hspace=0.04, wspace=0.14)

    # (a) PAC large-scale χ₂₀₀ pan-tropical (Walker) — full width
    axP = fig.add_subplot(gtop[0], projection=MP.PROJ)
    mP = MP.plot_field(axP, chi * 1e-6, kind="msl", cmap=CHI_CMAP, vmax=chi_vmax)
    if sig:
        MP.stipple(axP, chi_s, size=0.5, step=2)
    MP.make_map_ax(axP, extent=box("PAC", False))
    axP.set_title(r"PAC $\cdot$ large-scale: $\chi_{200}$ (Walker cell)")
    MP.panel_label(axP, "a")
    caxP = fig.add_subplot(gtop[1]); _cbar_center(caxP, 0.45)
    cbP = fig.colorbar(mP, cax=caxP, orientation="horizontal")
    cbP.set_label(CHI_LAB, fontsize=STY.FS_LABEL); MP.fmt_cbar(cbP, decimals=1)
    cbP.ax.tick_params(labelsize=STY.FS_TICK, width=STY.LW_FRAME, length=2)
    cbP.outline.set_linewidth(STY.LW_FRAME)

    # (b) PAC local | (c) ATL | (d) MED — shading −∇·(qV)₈₅₀ (common range) + quiver on ATL/MED
    titles = [r"PAC $\cdot$ local: $-\nabla\!\cdot(q\mathbf{V})_{850}$",
              r"ATL $\cdot$ $q\mathbf{V}_{850}$ flux + convergence",
              r"MED $\cdot$ $q\mathbf{V}_{850}$ flux + convergence"]
    mM = None
    for c, (b, bx, ttl) in enumerate(zip(("PAC", "ATL", "MED"), bxs, titles)):
        ax = fig.add_subplot(gbot[0, c], projection=MP.PROJ)
        field = (mfcP if b == "PAC" else wet[b]["mfc"]) * 1e8
        sigf = mfcP_s if b == "PAC" else wet[b]["mfc_s"]
        mM = MP.plot_field(ax, field, kind="precip", cmap=MOIST_CMAP, vmax=MFC_VMAX)
        if sig:
            MP.stipple(ax, sigf, size=0.4, step=2)
        if b != "PAC":
            Q, _ = MP.quiver_field(ax, wet[b]["px"], wet[b]["py"], step=2, scale=QSCALE,
                                    width=0.005)
            MP.quiver_key(ax, Q, QREF, QLAB, scale=QSCALE, loc=QLOC[b],
                          box_w=0.47, box_h=0.25)
            MP.region_box(ax, box(b, True), ec="k", lw=0.8, ls="--")
        MP.make_map_ax(ax, extent=bx, labels_left=(c == 0))
        if b == "ATL":   # 10° labels collide at print size: label every 20°, keep 10° lines
            [g for g in ax.artists if isinstance(g, Gridliner)][-1].xlocator = mticker.FixedLocator([-40, -20, 0, 20])
            ax.gridlines(draw_labels=False, xlocs=range(-40, 31, 10), ylocs=[],
                         linewidth=STY.LW_GRID, color="0.6", alpha=0.6)
        ax.set_title(ttl)
        MP.panel_label(ax, "bcd"[c])
    caxM = fig.add_subplot(gbot[1, :]); _cbar_center(caxM, 0.45)
    cbM = fig.colorbar(mM, cax=caxM, orientation="horizontal", ticks=[-1, -0.5, 0, 0.5, 1])
    cbM.set_label(MFC_LAB, fontsize=STY.FS_LABEL)
    cbM.ax.tick_params(labelsize=STY.FS_TICK, width=STY.LW_FRAME, length=2)
    cbM.outline.set_linewidth(STY.LW_FRAME)

    suffix = "_detrend" if args.detrend else ""
    out = MP.figure_dir(args) / f"fig3_mechanism_obs{suffix}.png"
    STY.save(fig, out, dpi=args.dpi)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
