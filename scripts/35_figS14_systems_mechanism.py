#!/usr/bin/env python
"""Fig S14 (suplementario) — mecanismo de los SISTEMAS (multi-modelo medio), ESPEJO de F2.

Como F2 (mecanismo observado, ERA5) pero con el composite **one-model-one-vote de los sistemas que
pasan el gate** de SST al lead representativo: cada sistema regresa su campo de circulación sobre su
PROPIO U(modo 1), y se promedia entre sistemas. Stippling = **acuerdo de signo ≥ 2/3** de los
sistemas (análogo multi-modelo de la significación por permutación de obs).

Layout idéntico a F2 (lectura pareada obs↔sistemas): fila 1 = PAC χ₂₀₀ (Walker, ancho); fila 2 =
[PAC local −∇·(qv)₈₅₀ | ATL | MED] con quiver del flujo uvq₈₅₀ en ATL/MED (escala común a ambos
paneles + flecha de referencia, como en F2; `MP.quiver_field`/`MP.quiver_key`).

Uso:
    python scripts/35_figS14_systems_mechanism.py            # lead 1, gate-passers
    python scripts/35_figS14_systems_mechanism.py --lead 2 --detrend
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

from sahelsst import config as C
from sahelsst.analysis import screening as SC
from sahelsst.analysis import mca_teleconnection as MT
from sahelsst.analysis import mechanism as ME
from sahelsst.plotting import maps as MP

CHI_CMAP = "RdBu_r"
MOIST_CMAP = "BrBG"
PCTL = 96
AGREE = 2 / 3                       # umbral de acuerdo de signo para stippling


def _pvmax(da):
    v = float(np.nanpercentile(np.abs(da.values), PCTL))
    return v if v > 0 else 1.0


def _mmm(pats):
    """Media one-model-one-vote + fracción de acuerdo de signo (sobre sistemas con dato)."""
    stk = xr.concat(pats, dim="sys")
    mean = stk.mean("sys", skipna=True)
    n = stk.notnull().sum("sys")
    agree = (np.sign(stk) == np.sign(mean)).where(stk.notnull()).sum("sys") / n.where(n > 0)
    return mean, agree


def _stipple_agree(ax, mean, agree):
    MP.stipple(ax, mean.where(agree >= AGREE), size=2, step=2)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--lead", type=int, default=1)
    ap.add_argument("--detrend", action="store_true")
    args = ap.parse_args()
    cfg = C.load_config()
    suffix = "_detrend" if args.detrend else ""
    box = lambda b, lo: ME._sector(cfg, b, local=lo)[0]

    met = list(csv.DictReader(open(C.data_dir("interim", cfg) / "metrics" / f"metrics{suffix}.csv")))
    gate = {b: sorted({r["system"] for r in met if r["basin"] == b
                       and int(r["lead"]) == args.lead and r["acc_passes"] == "True"})
            for b in ("PAC", "ATL", "MED")}

    def _scal_pats(systems, name, b, local):
        """Patrones (lat,lon) por sistema para un campo escalar; salta sistemas sin la variable."""
        pats = []
        for s in systems:
            if ME.missing_vars(s, args.lead, b, cfg, local=local):
                continue
            try:
                sst_s = SC.load_sst(s, args.lead, cfg); pcp_s = MT.load_precip(s, args.lead, cfg)
                yrs, u = ME.mode1_u(sst_s, pcp_s, cfg, b, detrend=args.detrend)
                p = ME.regress_on_u(ME.build_field(name, ME._source(s, args.lead, cfg)),
                                    u, yrs, box(b, local))
                pats.append(p)
            except Exception as e:                          # var ausente / nivel enmascarado
                print(f"  skip {s} {b} {name}: {e}")
        return pats

    def _vec_pats(systems, name, b):
        """Patrones (px,py) por sistema para un campo vectorial (uvq850)."""
        pxs, pys = [], []
        for s in systems:
            if ME.missing_vars(s, args.lead, b, cfg, local=False):
                continue
            try:
                sst_s = SC.load_sst(s, args.lead, cfg); pcp_s = MT.load_precip(s, args.lead, cfg)
                yrs, u = ME.mode1_u(sst_s, pcp_s, cfg, b, detrend=args.detrend)
                fx, fy = ME.build_field(name, ME._source(s, args.lead, cfg))
                pxs.append(ME.regress_on_u(fx, u, yrs, box(b, False)))
                pys.append(ME.regress_on_u(fy, u, yrs, box(b, False)))
            except Exception as e:
                print(f"  skip {s} {b} {name}: {e}")
        return pxs, pys

    # --- composites (n = nº de sistemas REALMENTE promediados por panel; humedad excluye sin-q850) ---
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

    # flechas (c, d): escala COMÚN a ambos paneles + flecha de referencia (valor redondo ≈ 0.8 del
    # máximo conjunto; unidades del flujo qV: kg kg⁻¹ m s⁻¹ por σ de U, como la colorbar)
    qmag = {b: float(np.nanmax(np.hypot(wet[b]["px"].values, wet[b]["py"].values)))
            for b in ("ATL", "MED")}
    QSCALE = max(qmag.values()) * 15
    QREF = MP.nice_round(0.8 * max(qmag.values()))
    QLAB = rf"{QREF * 1e3:g}$\times10^{{-3}}$" + "\n" + r"kg kg$^{-1}$ m s$^{-1}$"
    QLOC = {"ATL": "lower right", "MED": "lower left"}   # esquinas sin cruzar la caja local
    print(f"quiver |qV|max ATL={qmag['ATL']:.3e} MED={qmag['MED']:.3e} -> ref={QREF:.3e}")

    asp = lambda bx: (bx[1] - bx[0]) / (bx[3] - bx[2])
    bxs = [box("PAC", True), box("ATL", False), box("MED", False)]

    fig = plt.figure(figsize=(16, 9))
    gs = fig.add_gridspec(2, 1, height_ratios=[0.85, 1.3], hspace=0.30)
    gtop = gs[0].subgridspec(2, 1, height_ratios=[1, 0.08], hspace=0.32)
    gbot = gs[1].subgridspec(2, 3, height_ratios=[1, 0.05],
                             width_ratios=[asp(bx) for bx in bxs], hspace=0.30, wspace=0.14)

    # (a) PAC large-scale χ₂₀₀ — composite multi-modelo
    axP = fig.add_subplot(gtop[0], projection=MP.PROJ)
    mP = MP.plot_field(axP, chi_m * 1e-6, kind="msl", cmap=CHI_CMAP, vmax=chi_vmax)
    _stipple_agree(axP, chi_m * 1e-6, chi_a)
    MP.make_map_ax(axP, extent=box("PAC", False), label_size=11)
    axP.set_title(rf"PAC $\cdot$ large-scale: $\chi_{{200}}$ (Walker)  —  {n_chi}-system mean", fontsize=13)
    MP.panel_label(axP, "a")
    caxP = fig.add_subplot(gtop[1]); MP._noop = None
    p = caxP.get_position(); caxP.set_position([p.x0 + p.width * 0.275, p.y0, p.width * 0.45, p.height])
    cbP = fig.colorbar(mP, cax=caxP, orientation="horizontal")
    cbP.set_label(CHI_LAB, fontsize=11); cbP.ax.tick_params(labelsize=10); MP.fmt_cbar(cbP, decimals=1)

    # (b) PAC local | (c) ATL | (d) MED — −∇·(qV)₈₅₀ + quiver del flujo en ATL/MED
    titles = [rf"PAC $\cdot$ local: $-\nabla\!\cdot(q\mathbf{{V}})_{{850}}$  ({n_mfcP} sys)",
              rf"ATL $\cdot$ $q\mathbf{{V}}_{{850}}$ flux + convergence  ({wet['ATL']['n']} sys)",
              rf"MED $\cdot$ $q\mathbf{{V}}_{{850}}$ flux + convergence  ({wet['MED']['n']} sys)"]
    mM = None
    for c, (b, bx, ttl) in enumerate(zip(("PAC", "ATL", "MED"), bxs, titles)):
        ax = fig.add_subplot(gbot[0, c], projection=MP.PROJ)
        mean = (mfcP_m if b == "PAC" else wet[b]["m"]) * 1e8
        agr = mfcP_a if b == "PAC" else wet[b]["a"]
        mM = MP.plot_field(ax, mean, kind="precip", cmap=MOIST_CMAP, vmax=MFC_VMAX)
        _stipple_agree(ax, mean, agr)
        if b != "PAC":
            Q, _ = MP.quiver_field(ax, wet[b]["px"], wet[b]["py"], step=2, scale=QSCALE)
            MP.quiver_key(ax, Q, QREF, QLAB, scale=QSCALE, loc=QLOC[b])
            MP.region_box(ax, box(b, True), ec="k", lw=1.4, ls="--")
        MP.make_map_ax(ax, extent=bx, labels_left=(c == 0), label_size=11, coast_lw=1.1)
        ax.set_title(ttl, fontsize=12)
        MP.panel_label(ax, "bcd"[c])
    caxM = fig.add_subplot(gbot[1, :])
    p = caxM.get_position(); caxM.set_position([p.x0 + p.width * 0.275, p.y0, p.width * 0.45, p.height])
    cbM = fig.colorbar(mM, cax=caxM, orientation="horizontal", ticks=[-1, -0.5, 0, 0.5, 1])
    cbM.set_label(MFC_LAB, fontsize=11); cbM.ax.tick_params(labelsize=10)

    out = C.repo_root() / "figures" / "diagnostic" / f"figS14_systems_mechanism{suffix}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=300, bbox_inches="tight")
    print(f"OK -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
