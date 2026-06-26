#!/usr/bin/env python
"""F2 (manuscrito) — mecanismo OBSERVADO (ERA5), dos firmas por cuenca, regresado sobre U(modo 1).

Las DOS firmas de cada teleconexión (D-17), con significación (permutación+FDR) en los escalares:
- **PAC** (vía dinámica): χ₂₀₀ pan-tropical (Walker) + panel de −∇·(qv)₈₅₀ (mfc850, firma local
  UNIFICADA a las tres cuencas el 2026-06-22; −∇·v₈₅₀ de masa = robustez suplementaria).
- **ATL/MED** (vía húmeda): quiver del flujo uvq₈₅₀ + shading de −∇·(qv)₈₅₀ (convergencia);
  caja de métrica local dashed.

Layout: fila 1 = [PAC χ₂₀₀ (ancho) | PAC −∇·(qv)₈₅₀]; fila 2 = [ATL | MED] (grandes).

Uso:
    python scripts/15_fig2_mechanism_obs.py            # señal completa, con significación
    python scripts/15_fig2_mechanism_obs.py --detrend
    python scripts/15_fig2_mechanism_obs.py --no-sig   # sin stippling (rápido)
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

from sahelsst import config as C
from sahelsst.analysis import screening as SC
from sahelsst.analysis import mca_teleconnection as MT
from sahelsst.analysis import mechanism as ME
from sahelsst.plotting import maps as MP

CHI_CMAP = "RdBu_r"     # χ₂₀₀ (dinámica de altura)
MASS_CMAP = "PuOr"      # PAC local: −∇·(qv)₈₅₀ (mfc850, unif. 2026-06-22) en gama propia (≠ ATL/MED)
MOIST_CMAP = "BrBG"     # ATL/MED: convergencia de HUMEDAD (verde=converge)
PCTL = 96               # percentil para vmax (contraste robusto a outliers)


def _scalar(name, box, u, yrs, src, sig, nperm):
    r = ME.regress_on_u(ME.build_field(name, src), u, yrs, box, sig=sig, n_permutations=nperm)
    return r if sig else (r, None)


def _vector(name, box, u, yrs, src):
    fx, fy = ME.build_field(name, src)
    return ME.regress_on_u(fx, u, yrs, box), ME.regress_on_u(fy, u, yrs, box)


def _pvmax(da):
    v = float(np.nanpercentile(np.abs(da.values), PCTL))
    return v if v > 0 else 1.0


def _quiver(ax, px, py, *, step):
    px = px.transpose("lat", "lon"); py = py.transpose("lat", "lon")
    LON, LAT = np.meshgrid(px.lon.values, py.lat.values)
    U, V = px.values, py.values
    sl = (slice(None, None, step), slice(None, None, step))
    LON, LAT, U, V = LON[sl], LAT[sl], U[sl], V[sl]
    ok = np.isfinite(U) & np.isfinite(V)
    LON, LAT, U, V = (a[ok] for a in (LON, LAT, U, V))
    mag = np.nanmax(np.hypot(U, V)); scale = mag * 15 if mag > 0 else None
    ax.quiver(LON, LAT, U, V, color="k", transform=MP.PROJ, scale=scale,
              width=0.006, zorder=5)


def _hcbar(fig, m, ax, label, **kw):
    cb = fig.colorbar(m, ax=ax, orientation="horizontal",
                      fraction=kw.get("fraction", 0.05), pad=kw.get("pad", 0.1))
    cb.set_label(label, size=7.5); cb.ax.tick_params(labelsize=7)
    MP.fmt_cbar(cb, decimals=1); return cb


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--detrend", action="store_true")
    ap.add_argument("--no-sig", action="store_true", help="sin significación (rápido)")
    ap.add_argument("--n-permutations", type=int, default=300)
    args = ap.parse_args()
    sig = not args.no_sig

    cfg = C.load_config()
    sst = SC.load_obs_sst(cfg); pcp = MT.load_obs_precip(cfg)
    src = ME._source("obs", 0, cfg); nperm = args.n_permutations
    U = {b: ME.mode1_u(sst, pcp, cfg, b, detrend=args.detrend) for b in ("PAC", "ATL", "MED")}
    box = lambda b, lo: ME._sector(cfg, b, local=lo)[0]

    # --- patrones ---
    yP, uP = U["PAC"]
    chi, chi_s = _scalar("vpot200", box("PAC", False), uP, yP, src, sig, nperm)
    mfcP, mfcP_s = _scalar("mfc850", box("PAC", True), uP, yP, src, sig, nperm)   # local uniforme
    wet = {}
    for b in ("ATL", "MED"):
        yb, ub = U[b]
        mfc, mfc_s = _scalar("mfc850", box(b, False), ub, yb, src, sig, nperm)
        px, py = _vector("uvq850", box(b, False), ub, yb, src)
        wet[b] = dict(mfc=mfc, mfc_s=mfc_s, px=px, py=py)
    mfc_vmax = max(_pvmax(wet[b]["mfc"] * 1e8) for b in ("ATL", "MED"))   # cbar común ATL/MED

    fig = plt.figure(figsize=(14, 9))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.15], hspace=0.28)
    top = gs[0].subgridspec(1, 2, width_ratios=[2.9, 1.0], wspace=0.08)
    bot = gs[1].subgridspec(1, 2, wspace=0.13)

    # fila 1 izq: PAC χ₂₀₀ pan-tropical
    axP = fig.add_subplot(top[0], projection=MP.PROJ)
    mP = MP.plot_field(axP, chi * 1e-6, kind="msl", cmap=CHI_CMAP, vmax=_pvmax(chi * 1e-6))
    if sig:
        MP.stipple(axP, chi_s, size=1.4, step=3)
    MP.make_map_ax(axP, extent=box("PAC", False))
    axP.set_title("PAC · large-scale — χ₂₀₀ (Walker cell)", fontsize=10.5)
    _hcbar(fig, mP, axP, "χ₂₀₀ (×10⁶ m² s⁻¹ / σU)", fraction=0.05, pad=0.16)

    # row 1 right: PAC local moisture-flux convergence (mfc850, uniform with ATL/MED)
    axPL = fig.add_subplot(top[1], projection=MP.PROJ)
    aPL = mfcP * 1e8
    mPL = MP.plot_field(axPL, aPL, kind="precip", cmap=MOIST_CMAP, vmax=_pvmax(aPL))
    if sig:
        MP.stipple(axPL, mfcP_s, size=2, step=2)
    MP.make_map_ax(axPL, extent=box("PAC", True), labels_left=False)
    axPL.set_title("PAC · local — −∇·(qv)₈₅₀", fontsize=9.5)
    _hcbar(fig, mPL, axPL, "−∇·(qv)₈₅₀ (×10⁻⁸ kg kg⁻¹ s⁻¹ / σU)", fraction=0.06, pad=0.16)

    # row 2: ATL | MED — quiver of the moisture flux + shading of its convergence
    axW = []
    for col, b in enumerate(("ATL", "MED")):
        ax = fig.add_subplot(bot[col], projection=MP.PROJ); axW.append(ax)
        mW = MP.plot_field(ax, wet[b]["mfc"] * 1e8, kind="precip", cmap=MOIST_CMAP, vmax=mfc_vmax)
        if sig:
            MP.stipple(ax, wet[b]["mfc_s"], size=2, step=2)
        _quiver(ax, wet[b]["px"], wet[b]["py"], step=2)
        MP.region_box(ax, box(b, True), ec="k", lw=1.3, ls="--")
        MP.make_map_ax(ax, extent=box(b, False), labels_left=(col == 0))
        ax.set_title(f"{b} · large-scale flux uvq₈₅₀ + local −∇·(qv)₈₅₀", fontsize=10)
    _hcbar(fig, mW, axW, "−∇·(qv)₈₅₀ (×10⁻⁸ kg kg⁻¹ s⁻¹ / σU)", fraction=0.045, pad=0.12)

    filt = "detrended (attribution)" if args.detrend else "full signal (primary)"
    fig.suptitle(f"Figure 2 — Observed mechanism (ERA5), two signatures per basin — {filt}", fontsize=12)
    suffix = "_detrend" if args.detrend else ""
    out = C.repo_root() / "figures" / "diagnostic" / f"fig2_mechanism_obs{suffix}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=130, bbox_inches="tight")
    print(f"OK -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
