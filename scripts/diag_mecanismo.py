#!/usr/bin/env python
"""Faro de MECANISMO (Paso B): circulación regresada sobre U (modo 1) — OBS(ERA5) vs sistema.

Por cuenca (columna) dibuja el escalar mecanístico representativo regresado sobre U en su sector
pre-registrado, para OBS (fila 1) y un sistema/lead (fila 2), con stippling de significación y la
caja del sector (dashed). Eyeball de la faceta M1-mecanismo (cierra el dictamen físico):
- ETPAC: χ₂₀₀ (potencial de velocidad 200 hPa) — célula de Walker/overturning.
- ETATL: MSLP — vaguada monzónica de capas bajas (el flujo de humedad va aparte, vector).
- MED  : v·q₈₅₀ — transporte meridional de humedad Med→Sáhara→Sahel.

Uso:
    python scripts/diag_mecanismo.py --system ecmwf_s51 --lead 1
    python scripts/diag_mecanismo.py --detrend
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from sahelsst import config as C
from sahelsst.analysis import screening as SC
from sahelsst.analysis import mca_teleconnection as MT
from sahelsst.analysis import mechanism as ME
from sahelsst.plotting import maps as MP

BASINS = ("ETPAC", "ETATL", "MED")
# escalar representativo por cuenca: (campo, etiqueta, factor de escala display). La MÉTRICA va
# sobre el vector completo uvq850 en ETATL/MED; el faro muestra el componente meridional v·q (clave
# del transporte) como escalar — el quiver del vector completo se añade en D-14.
REP = {"ETPAC": ("vpot200", "χ₂₀₀ (×10⁶ m² s⁻¹ / σU)", 1e-6),
       "ETATL": ("vq850",   "v·q₈₅₀ (transporte / σU)", 1.0),
       "MED":   ("vq850",   "v·q₈₅₀ (transporte / σU)", 1.0)}


def _pattern(system, lead, basin, field, cfg, sst_obs, pcp_obs, detrend, nperm):
    """(slope, sig) del campo escalar regresado sobre U(modo 1) en el sector de la cuenca."""
    box, _ = ME._sector(cfg, basin)
    if system == "obs":
        sst_da, pcp_da = sst_obs, pcp_obs
    else:
        sst_da, pcp_da = SC.load_sst(system, lead, cfg), MT.load_precip(system, lead, cfg)
    yrs, u = ME.mode1_u(sst_da, pcp_da, cfg, basin, detrend=detrend)
    fld = ME.build_field(field, ME._source(system, lead, cfg))
    return ME.regress_on_u(fld, u, yrs, box, sig=True, n_permutations=nperm)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--system", default="ecmwf_s51")
    ap.add_argument("--lead", type=int, default=1)
    ap.add_argument("--detrend", action="store_true")
    ap.add_argument("--n-permutations", type=int, default=300)
    ap.add_argument("--layout", choices=["grid", "stacked"], default="stacked",
                    help="stacked (def)=ETPAC ancho completo + ETATL/MED regionales (2×2); grid=2×3")
    args = ap.parse_args()

    cfg = C.load_config()
    sst_obs = SC.load_obs_sst(cfg); pcp_obs = MT.load_obs_precip(cfg)

    pats = {}
    for basin in BASINS:
        field, _, fac = REP[basin]
        for sysk, lead in (("obs", 0), (args.system, args.lead)):
            sl, sg = _pattern(sysk, lead, basin, field, cfg, sst_obs, pcp_obs,
                              args.detrend, args.n_permutations)
            pats[(sysk, basin)] = (sl * fac, sg * fac)

    vmax = {b: max(float(abs(pats[(s, b)][0]).max()) for s in ("obs", args.system))
            for b in BASINS}

    def _panel(ax, sysk, basin, *, title=None, rlabel=None, labels_bottom=True,
               labels_left=True):
        box, _ = ME._sector(cfg, basin)
        sl, sg = pats[(sysk, basin)]
        cmap = "PuOr" if basin == "MED" else "RdBu_r"
        m = MP.plot_field(ax, sl, kind="msl", vmax=vmax[basin], cmap=cmap)
        MP.stipple(ax, sg, size=2, step=2)
        # display == sector métrico → la caja coincidiría con el borde del panel (no se dibuja).
        MP.make_map_ax(ax, extent=box, labels_left=labels_left, labels_bottom=labels_bottom)
        if title:
            ax.set_title(title, fontsize=11)
        if rlabel:
            ax.text(-0.05 if basin == "ETPAC" else -0.14, 0.5, rlabel, transform=ax.transAxes,
                    rotation=90, va="center", ha="center", fontweight="bold", fontsize=10)
        return m

    filt = "detrend (atribución)" if args.detrend else "señal completa (primario)"
    rlab = {"obs": "obs (ERA5)", args.system: f"{args.system} L{args.lead}"}

    if args.layout == "grid":
        fig, axes = plt.subplots(2, 3, figsize=(15, 6.6), subplot_kw={"projection": MP.PROJ})
        col_m = {}
        for i, sysk in enumerate(("obs", args.system)):
            for j, basin in enumerate(BASINS):
                col_m[j] = _panel(axes[i, j], sysk, basin,
                                  title=basin if i == 0 else None,
                                  rlabel=rlab[sysk] if j == 0 else None,
                                  labels_bottom=(i == 1), labels_left=(j == 0))
        for j, basin in enumerate(BASINS):
            cb = fig.colorbar(col_m[j], ax=[axes[0, j], axes[1, j]],
                              orientation="horizontal", fraction=0.05, pad=0.08)
            cb.ax.tick_params(labelsize=7); cb.set_label(REP[basin][1], size=8)
            MP.fmt_cbar(cb, decimals=1)
    else:  # stacked: ETPAC a ancho completo (2 filas), ETATL+MED regionales debajo (2×2)
        fig = plt.figure(figsize=(13, 9))
        gs = fig.add_gridspec(4, 2, height_ratios=[1.05, 1.05, 1.9, 1.9],
                              hspace=0.32, wspace=0.12)
        axP = [fig.add_subplot(gs[k, :], projection=MP.PROJ) for k in (0, 1)]
        mP = None
        for k, sysk in enumerate(("obs", args.system)):
            mP = _panel(axP[k], sysk, "ETPAC", title="ETPAC — χ₂₀₀" if k == 0 else None,
                        rlabel=rlab[sysk], labels_bottom=(k == 1))
        cbP = fig.colorbar(mP, ax=axP, orientation="vertical", fraction=0.012, pad=0.01)
        cbP.ax.tick_params(labelsize=7); cbP.set_label(REP["ETPAC"][1], size=8)
        MP.fmt_cbar(cbP, decimals=1)
        for col, basin in enumerate(("ETATL", "MED")):
            axr = [fig.add_subplot(gs[2 + k, col], projection=MP.PROJ) for k in (0, 1)]
            mb = None
            for k, sysk in enumerate(("obs", args.system)):
                mb = _panel(axr[k], sysk, basin, title=basin if k == 0 else None,
                            rlabel=(rlab[sysk] if col == 0 else None),
                            labels_bottom=(k == 1), labels_left=(col == 0))
            cb = fig.colorbar(mb, ax=axr, orientation="horizontal", fraction=0.05, pad=0.1)
            cb.ax.tick_params(labelsize=7); cb.set_label(REP[basin][1], size=8)
            MP.fmt_cbar(cb, decimals=1)

    fig.suptitle(f"Faro de mecanismo (M1-circulación, modo 1) — OBS vs {args.system} "
                 f"L{args.lead} — {filt}", fontsize=12)
    suffix = "_detrend" if args.detrend else ""
    lay = "" if args.layout == "grid" else "_stacked"
    out = C.repo_root() / "figures" / "diagnostic" / \
        f"mecanismo_{args.system}_L{args.lead}{suffix}{lay}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=130, bbox_inches="tight")
    print(f"OK -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
