#!/usr/bin/env python
"""Ensamblaje de métricas de teleconexión (D-12) + scatter central fidelidad↔ACC (M3).

M1 de DOS FACETAS (validado 2026-06-17): sobre la caja Sahel el footprint es casi uniforme →
la congruencia capta signo+amplitud de la RESPUESTA (predecibilidad) pero la pattern-corr ≈0; la
estructura espacial (dipolo Guinea-Sahel) vive en el dominio mayor. Por eso M1 reporta:
  - `m1_response`  = congruencia @ SAHEL          (fidelidad de respuesta; PRIMARIA, pre-registrada)
  - `m1_structure` = pattern_corr @ África Occ.   (fidelidad de estructura espacial; complementaria)
Se guardan también las otras dos combinaciones (congr_waf, pcorr_sahel) como referencia.

Combina por celda (sistema, cuenca, lead): M1 (2 facetas) + M2 (rUV, SCF) + ACC del cribado
(acc_index, passes) + trend_corr_u (salvaguarda D-16).
Salida: data/interim/metrics/metrics{,_detrend}.csv + scatter central (Y=m1_response) +
scatter bivariado de fidelidad (respuesta vs estructura, hacia F7).

PRIMARIO = señal completa; `--detrend` usa el suplemento de atribución.

Uso:
    python scripts/06_metrics.py
    python scripts/06_metrics.py --detrend
    python scripts/06_metrics.py --weighting obs_significance   # sensibilidad de M1
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import xarray as xr

from sahelsst import config as C
from sahelsst.analysis import metrics as M

BASINS = ("ETPAC", "ETATL", "MED")
COL = {"ETPAC": "#d1495b", "ETATL": "#3a7ca5", "MED": "#e3a008"}
MK = {1: "o", 2: "s", 3: "^"}


def _read_csv(path):
    return list(csv.DictReader(open(path)))


def _fingerprint(rows, path, filt):
    """Matriz huella system-specific: filas=sistemas, cols=cuenca×lead, color=fidelidad respuesta.

    Recuadro negro = pasa el gate ACC (D-10). Permite leer QUÉ sistema hace QUÉ por cuenca/lead.
    """
    import numpy as np
    systems = sorted({r["system"] for r in rows})
    cols = [(b, l) for b in BASINS for l in (1, 2, 3)]
    val = {(r["system"], r["basin"], r["lead"]): r for r in rows}
    Z = np.full((len(systems), len(cols)), np.nan)
    for i, s in enumerate(systems):
        for j, (b, l) in enumerate(cols):
            r = val.get((s, b, l))
            if r:
                Z[i, j] = r["m1_response"]

    fig, ax = plt.subplots(figsize=(10, 7))
    im = ax.imshow(Z, cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
    n_fail = 0
    for i, s in enumerate(systems):
        for j, (b, l) in enumerate(cols):
            r = val.get((s, b, l))
            if not r:
                continue
            ax.text(j, i, f"{r['m1_response']:+.2f}", ha="center", va="center",
                    fontsize=6, color="k" if abs(r["m1_response"]) < 0.6 else "w")
            if r["acc_passes"] != "True":          # marcar SOLO las que NO pasan el gate (raras)
                n_fail += 1
                ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, fill=False,
                                           ec="k", lw=1.6, hatch="xxx"))
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels([f"{b}\nL{l}" for b, l in cols], fontsize=7)
    ax.set_yticks(range(len(systems))); ax.set_yticklabels(systems, fontsize=8)
    for x in (2.5, 5.5):
        ax.axvline(x, color="k", lw=1.2)
    fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02,
                 label="fidelidad de respuesta (congruencia @ Sahel)")
    ax.set_title(f"Huella de fidelidad por sistema — rayado = NO pasa gate ACC "
                 f"({n_fail}/{Z.size}) — {filt}", fontsize=11)
    fig.savefig(path, dpi=130, bbox_inches="tight")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--detrend", action="store_true")
    ap.add_argument("--weighting", choices=["obs_magnitude", "obs_significance"],
                    default="obs_magnitude")
    ap.add_argument("--mode", type=int, default=1)
    args = ap.parse_args()

    cfg = C.load_config()
    suffix = "_detrend" if args.detrend else ""
    mca_dir = C.data_dir("interim", cfg) / "mca"
    scr_dir = C.data_dir("interim", cfg) / "screening"
    out_dir = C.data_dir("interim", cfg) / "metrics"
    out_dir.mkdir(parents=True, exist_ok=True)

    fp = xr.open_dataset(mca_dir / f"mca_footprints{suffix}.nc").sel(mode=args.mode)
    scal = {(r["cell"], r["mode"]): r
            for r in _read_csv(mca_dir / f"mca_scalars{suffix}.csv")}
    # ACC del cribado: clave (system, basin, lead)
    acc = {(r["system"], r["basin"], r["lead"]): r
           for r in _read_csv(scr_dir / f"sst_screening{suffix}.csv")}

    sahel_box = cfg["regions"]["SAHEL"]["box"]
    waf_box = cfg["regression_domains"]["precip"]["box"]

    def _fid(obs_cell, cell, box):
        return M.footprint_fidelity(
            fp["precip_het"].sel(cell=obs_cell), fp["precip_het"].sel(cell=cell),
            domain_box=box, weighting=args.weighting,
            obs_sig=(fp["precip_het_sig"].sel(cell=obs_cell)
                     if args.weighting == "obs_significance" else None))

    rows = []
    for cell in fp["cell"].values:
        cell = str(cell)
        if cell.startswith("obs_"):
            continue
        system, basin, leadtok = cell.rsplit("_", 2)
        lead = int(leadtok.replace("lead", ""))
        obs_cell = f"obs_{basin}"
        sah = _fid(obs_cell, cell, sahel_box)
        waf = _fid(obs_cell, cell, waf_box)
        sc = scal[(cell, str(args.mode))]
        ac = acc.get((system, basin, str(lead)), {})
        rows.append(dict(
            system=system, basin=basin, lead=lead, mode=args.mode,
            # M1 dos facetas (titulares)
            m1_response=sah["congruence"],        # congruencia @ Sahel (primaria)
            m1_structure=waf["pattern_corr"],     # pattern-corr @ África Occ. (estructura)
            # referencia: las otras dos combinaciones
            congr_waf=waf["congruence"], pcorr_sahel=sah["pattern_corr"],
            n_sahel=sah["n_points"], n_waf=waf["n_points"],
            # M2 + ACC + salvaguarda
            r_uv=float(sc["r_uv"]), scf=float(sc["scf"]),
            trend_corr_u=float(sc["trend_corr_u"]),
            acc_index=float(ac.get("acc_index", "nan")),
            acc_passes=ac.get("passes", ""),
        ))

    tag = "" if args.weighting == "obs_magnitude" else f"_{args.weighting}"
    csv_path = out_dir / f"metrics{suffix}{tag}.csv"
    with open(csv_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)

    from matplotlib.lines import Line2D
    filt = "detrend (atribución)" if args.detrend else "señal completa (primario)"

    def _legend(ax):
        leg = ([Line2D([], [], marker="o", color=COL[b], ls="", label=b) for b in BASINS] +
               [Line2D([], [], marker=MK[l], color="0.4", ls="", label=f"lead {l}") for l in (1, 2, 3)] +
               [Line2D([], [], marker="o", mfc="0.6", mec="k", ls="", label="pasa gate"),
                Line2D([], [], marker="o", mfc="0.6", mec="none", alpha=0.4, ls="", label="no pasa")])
        ax.legend(handles=leg, fontsize=8, ncol=2, loc="lower right")

    def _scatter(ax, xk, yk, xlim, ylim):
        for r in rows:
            passed = r["acc_passes"] == "True"
            ax.scatter(r[xk], r[yk], c=COL[r["basin"]], marker=MK[r["lead"]],
                       s=60, alpha=0.85 if passed else 0.3,
                       edgecolors="k" if passed else "none", linewidths=0.6)
        ax.axhline(0, color="grey", lw=.6); ax.axvline(0, color="grey", lw=.6)
        ax.set_xlim(*xlim); ax.set_ylim(*ylim)

    figd = C.repo_root() / "figures" / "diagnostic"
    figd.mkdir(parents=True, exist_ok=True)

    # scatter central M3: X=ACC (skill), Y=m1_response (fidelidad de respuesta)
    fig, ax = plt.subplots(figsize=(8, 6))
    _scatter(ax, "acc_index", "m1_response", (0, 1), (-1, 1))
    ax.set_xlabel("ACC del índice de SST de cuenca (skill, D-10)")
    ax.set_ylabel("fidelidad de RESPUESTA — congruencia @ Sahel (M1)")
    ax.set_title(f"Scatter central: fidelidad↔skill (modo {args.mode}) — {filt}")
    _legend(ax)
    fig.savefig(figd / f"scatter_fidelity_acc{suffix}{tag}.png", dpi=130, bbox_inches="tight")

    # scatter bivariado de fidelidad (hacia F7): respuesta vs estructura (ejes simétricos)
    fig2, ax2 = plt.subplots(figsize=(7, 6.5))
    _scatter(ax2, "m1_response", "m1_structure", (-1, 1), (-1, 1))
    ax2.set_aspect("equal")
    ax2.set_xlabel("fidelidad de RESPUESTA — congruencia @ Sahel")
    ax2.set_ylabel("fidelidad de ESTRUCTURA — pattern-corr @ África Occ.")
    ax2.set_title(f"Fidelidad: respuesta vs estructura (modo {args.mode}) — {filt}")
    _legend(ax2)
    fig2.savefig(figd / f"scatter_fidelity_bivar{suffix}{tag}.png", dpi=130, bbox_inches="tight")

    # matriz HUELLA system-specific (embrión F7): filas=sistemas, cols=cuenca×lead
    _fingerprint(rows, figd / f"fingerprint_fidelity{suffix}{tag}.png", filt)

    print(f"OK: {len(rows)} celdas → {csv_path}")
    print(f"  scatter central -> {figd / f'scatter_fidelity_acc{suffix}{tag}.png'}")
    print(f"  scatter bivar   -> {figd / f'scatter_fidelity_bivar{suffix}{tag}.png'}")
    print(f"  fingerprint     -> {figd / f'fingerprint_fidelity{suffix}{tag}.png'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
