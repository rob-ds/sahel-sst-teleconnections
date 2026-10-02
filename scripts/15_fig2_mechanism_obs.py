#!/usr/bin/env python
"""F2 (manuscrito) — mecanismo OBSERVADO (ERA5), dos firmas por cuenca, regresado sobre U(modo 1).

Las DOS firmas de cada teleconexión (D-17), con significación (permutación+FDR) en los escalares:
- **PAC** (vía dinámica): χ₂₀₀ pan-tropical (Walker) + panel de −∇·(qv)₈₅₀ (mfc850, firma local
  UNIFICADA a las tres cuencas el 2026-06-22; −∇·v₈₅₀ de masa = robustez suplementaria).
- **ATL/MED** (vía húmeda): quiver del flujo uvq₈₅₀ + shading de −∇·(qv)₈₅₀ (convergencia);
  caja de métrica local dashed. Flechas con escala COMÚN a (c) y (d) y flecha de referencia
  (`MP.quiver_key`, 2026-09-11; antes cada panel se escalaba a su propio máximo, sin referencia).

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


def _hcbar(fig, m, ax, label, **kw):
    cb = fig.colorbar(m, ax=ax, orientation="horizontal",
                      fraction=kw.get("fraction", 0.05), pad=kw.get("pad", 0.1))
    cb.set_label(label, size=11); cb.ax.tick_params(labelsize=10)
    MP.fmt_cbar(cb, decimals=1); return cb


def _cbar_center(cax, frac=0.5):
    """Estrecha la colorbar a `frac` de su ancho y la centra horizontalmente."""
    p = cax.get_position()
    w = p.width * frac
    cax.set_position([p.x0 + (p.width - w) / 2, p.y0, w, p.height])


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--detrend", action="store_true")
    ap.add_argument("--no-sig", action="store_true", help="sin significación (rápido)")
    ap.add_argument("--n-permutations", type=int, default=1000)   # uniforme con la vía ciencia
    MP.add_output_args(ap, 300)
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
    chi_vmax = float(np.ceil(_pvmax(chi * 1e-6)))
    MFC_VMAX = 1.0                                  # rango COMÚN −∇·(qV)₈₅₀ = -1..1 (×10⁻⁸)

    CHI_LAB = r"$\chi_{200}$  ($\times10^{6}$ m$^2$ s$^{-1}$ per $\sigma$ of U)"
    MFC_LAB = r"$-\nabla\!\cdot(q\mathbf{V})_{850}$  ($\times10^{-8}$ kg kg$^{-1}$ s$^{-1}$ per $\sigma$ of U)"

    # flechas (c, d): escala COMÚN a ambos paneles + flecha de referencia (valor redondo ≈ 0.8 del
    # máximo conjunto; unidades del flujo qV: kg kg⁻¹ m s⁻¹ por σ de U, como la colorbar)
    qmag = {b: float(np.nanmax(np.hypot(wet[b]["px"].values, wet[b]["py"].values)))
            for b in ("ATL", "MED")}
    QSCALE = max(qmag.values()) * 15
    QREF = MP.nice_round(0.8 * max(qmag.values()))
    QLAB = rf"{QREF * 1e3:g}$\times10^{{-3}}$" + "\n" + r"kg kg$^{-1}$ m s$^{-1}$"
    QLOC = {"ATL": "lower right", "MED": "lower left"}   # esquinas sin cruzar la caja local
    print(f"quiver |qV|max ATL={qmag['ATL']:.3e} MED={qmag['MED']:.3e} -> ref={QREF:.3e}")

    # fila inferior (b,c,d): ancho de columna ∝ aspect del dominio -> alturas iguales SIN
    # distorsión NI huecos (geografía real, sin expandir el extent)
    asp = lambda bx: (bx[1] - bx[0]) / (bx[3] - bx[2])
    bxs = [box("PAC", True), box("ATL", False), box("MED", False)]

    fig = plt.figure(figsize=(16, 9))
    gs = fig.add_gridspec(2, 1, height_ratios=[0.85, 1.3], hspace=0.30)
    gtop = gs[0].subgridspec(2, 1, height_ratios=[1, 0.08], hspace=0.32)
    gbot = gs[1].subgridspec(2, 3, height_ratios=[1, 0.05],
                             width_ratios=[asp(bx) for bx in bxs], hspace=0.30, wspace=0.14)

    # (a) PAC large-scale χ₂₀₀ pan-tropical (Walker) — todo el ancho
    axP = fig.add_subplot(gtop[0], projection=MP.PROJ)
    mP = MP.plot_field(axP, chi * 1e-6, kind="msl", cmap=CHI_CMAP, vmax=chi_vmax)
    if sig:
        MP.stipple(axP, chi_s, size=2.5, step=2)
    MP.make_map_ax(axP, extent=box("PAC", False), label_size=11)
    axP.set_title(r"PAC $\cdot$ large-scale: $\chi_{200}$ (Walker cell)", fontsize=13)
    MP.panel_label(axP, "a")
    caxP = fig.add_subplot(gtop[1]); _cbar_center(caxP, 0.45)
    cbP = fig.colorbar(mP, cax=caxP, orientation="horizontal")
    cbP.set_label(CHI_LAB, fontsize=11); cbP.ax.tick_params(labelsize=10); MP.fmt_cbar(cbP, decimals=1)

    # (b) PAC local | (c) ATL | (d) MED — shading −∇·(qV)₈₅₀ (rango común) + quiver en ATL/MED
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
            MP.stipple(ax, sigf, size=2, step=2)
        if b != "PAC":
            Q, _ = MP.quiver_field(ax, wet[b]["px"], wet[b]["py"], step=2, scale=QSCALE)
            MP.quiver_key(ax, Q, QREF, QLAB, scale=QSCALE, loc=QLOC[b])
            MP.region_box(ax, box(b, True), ec="k", lw=1.4, ls="--")
        MP.make_map_ax(ax, extent=bx, labels_left=(c == 0), label_size=11, coast_lw=1.1)
        ax.set_title(ttl, fontsize=12)
        MP.panel_label(ax, "bcd"[c])
    caxM = fig.add_subplot(gbot[1, :]); _cbar_center(caxM, 0.45)
    cbM = fig.colorbar(mM, cax=caxM, orientation="horizontal", ticks=[-1, -0.5, 0, 0.5, 1])
    cbM.set_label(MFC_LAB, fontsize=11); cbM.ax.tick_params(labelsize=10)

    suffix = "_detrend" if args.detrend else ""
    out = MP.figure_dir(args) / f"fig2_mechanism_obs{suffix}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=args.dpi, bbox_inches="tight")
    print(f"OK -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
