#!/usr/bin/env python
"""F7 (manuscrito) — el sesgo de estado medio degrada la teleconexión MÁS ALLÁ del skill SST.

Added-variable plot (partial-regression) por cuenca: x = residuo del SESGO de estado medio tras
regresar el skill SST (ACC); y = residuo de la fidelidad tras regresar ACC. La pendiente/correlación
de los residuos = aporte del sesgo CONTROLANDO por el skill SST. La variable estrella es el sesgo de
la convergencia climatológica del flujo de humedad (`mfc`); q̄ y |V̄| → suplementario (--bias).

Habla el mismo lenguaje visual que la Fig 7: tamaño de marcador = lead (1>2>3), marcador = cuenca
(o/s/^), relleno = mecanismo robusto (IC95 ∌ 0) vs hueco, reborde gris en robustos, barras 95% CI
de la fidelidad propagadas al espacio de residuos, recta de ajuste parcial.

Lee interim/metrics/meanstate_bias.csv (scripts/24_meanstate_bias.py).

Uso:
    python scripts/25_fig8_meanstate_bias.py                      # mfc, mecanismo (F7 principal)
    python scripts/25_fig8_meanstate_bias.py --bias q --fidelity fp     # suplementario

NOTA: en figures/diagnostic/ solo se mantiene la F7 del manuscrito principal (mfc · mecanismo).
Las variantes SUPLEMENTARIAS están borradas a propósito; regenerarlas más adelante (al montar el
material suplementario) con:
    for B in q wind; do for F in mech fp; do python scripts/25_fig8_meanstate_bias.py --bias $B --fidelity $F; done; done
    python scripts/25_fig8_meanstate_bias.py --bias mfc --fidelity fp   # endpoint lluvia (matiz PAC)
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
from sahelsst.plotting import maps as MP
from sahelsst.analysis import mechanism as ME
from sahelsst.core import stats as ST

BASINS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}
BMK = {"PAC": "o", "ATL": "s", "MED": "^"}        # marcador = cuenca (concordancia F6/F7)
LSZ = {1: 130, 2: 80, 3: 45}                       # tamaño = lead (+ grande = - lag)
N_BOOT, SEED = 1000, 0            # cluster bootstrap over systems, as scripts/29_rain_skill_a2.py
# término explícito por eje = LHS de la Eq (3), forma-δ (idéntico a la fila 'total' de S16)
XTERM = {"mfc": r"$\delta(-\nabla\!\cdot\bar{q}\bar{V})$",
         "q": r"$\delta(\bar{q}_{850})$", "wind": r"$\delta(|\bar{V}_{850}|)$"}
BIAS = {"mfc": ("b_mfc", "climatological moisture-flux convergence bias  −∇·(q̄V̄)"),
        "q": ("b_q", "mean low-level humidity bias  q̄₈₅₀"),
        "wind": ("b_wind", "mean low-level wind bias  |V̄₈₅₀|")}
FID = {"mech": ("mech", "MECHANISM fidelity", ("mech_lo", "mech_hi")),
       "fp": ("fp", "footprint STRUCTURE fidelity", ("fp_lo", "fp_hi"))}


def _plet(ax, letter):
    """Letra de panel (formato estándar): caja blanca en la esquina superior izquierda."""
    ax.text(0.025, 0.975, f"({letter})", transform=ax.transAxes, va="top", ha="left",
            fontsize=13, fontweight="bold", zorder=10,
            bbox=dict(boxstyle="square,pad=0.25", fc="white", ec="0.4", lw=0.6))


def _resid(y, x):
    """Residuos de y tras regresar sobre x (con intercepto)."""
    x = np.asarray(x, float); y = np.asarray(y, float)
    A = np.vstack([x, np.ones_like(x)]).T
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    return y - A @ coef


def _write(path, header, rows):
    """CSV dump; floats written with full precision."""
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        for row in rows:
            w.writerow([repr(float(v)) if isinstance(v, (float, np.floating)) else v for v in row])
    print(f"OK -> {path}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bias", choices=list(BIAS), default="mfc")
    ap.add_argument("--fidelity", choices=list(FID), default="mech")
    MP.add_output_args(ap, 600)
    args = ap.parse_args()
    cfg = C.load_config()
    bcol, blab = BIAS[args.bias]
    fcol, flab, (lo_k, hi_k) = FID[args.fidelity]

    rec = list(csv.DictReader(open(C.data_dir("interim", cfg) / "metrics" / "meanstate_bias.csv")))
    points, stats = [], []

    def robust_of(r):
        return (r.get("mech_robust") == "1") if args.fidelity == "mech" else bool(ME.is_robust(r.get("fp_lo")))

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 6.2), sharey=True)
    for pi, (ax, b) in enumerate(zip(axes, BASINS)):
        sub = [r for r in rec if r["basin"] == b]
        acc = [float(r["acc"]) for r in sub]
        x = [float(r[bcol]) for r in sub]
        y = [float(r[fcol]) for r in sub]
        ex = _resid(x, acc)            # sesgo | ACC
        ey = _resid(y, acc)            # fidelidad | ACC
        pred = np.asarray(y, float) - ey   # parte de la fidelidad explicada por ACC
        c = COL[b]
        ax.axhline(0, color="0.8", lw=.6); ax.axvline(0, color="0.8", lw=.6)
        for i, r in enumerate(sub):
            lead = int(r["lead"])
            # barra 95% CI de la fidelidad, propagada al espacio de residuos (resta de `pred`)
            if r.get(lo_k) not in (None, ""):
                ax.plot([ex[i]] * 2, [float(r[lo_k]) - pred[i], float(r[hi_k]) - pred[i]],
                        color=c, lw=0.5, alpha=0.22, zorder=2)
            robust = robust_of(r)
            ax.scatter(ex[i], ey[i], marker=BMK[b], s=LSZ[lead],
                       facecolor=c if robust else "none",
                       edgecolors="0.25" if robust else c,
                       linewidths=0.8 if robust else 2.0, alpha=0.9, zorder=3)
        # recta de ajuste parcial (todos los puntos) + r parcial | ACC
        sl, ic = np.polyfit(ex, ey, 1)
        xx = np.linspace(ex.min(), ex.max(), 50)
        ax.plot(xx, sl * xx + ic, color="0.3", lw=1.5, ls="--", zorder=2)
        pr = np.corrcoef(ex, ey)[0, 1]
        A, X, Y = (np.asarray(v, float) for v in (acc, x, y))
        lo, hi = ST.cluster_bootstrap_ci([r["system"] for r in sub],
                                         lambda k: ST.partial_corr(X[k], Y[k], A[k]),
                                         n_boot=N_BOOT, seed=SEED)
        stats.append([b, len(sub), len({r["system"] for r in sub}), float(pr), lo, hi, float(sl)])
        for i, r in enumerate(sub):
            points.append([r["system"], b, int(r["lead"]), acc[i], x[i], y[i], r.get(lo_k), r.get(hi_k),
                           robust_of(r), float(ex[i]), float(ey[i])])
        # caja "partial r" movida a la esquina superior DERECHA; letra de panel en la sup-izq
        ax.text(0.96, 0.96, f"partial r | ACC = {pr:+.2f}\n95% CI [{lo:+.2f}, {hi:+.2f}]\n"
                            f"(n={len(sub)}, leads 1–3)",
                transform=ax.transAxes, va="top", ha="right", fontsize=9.5,
                bbox=dict(boxstyle="round", fc="white", ec=c, alpha=0.9))
        _plet(ax, "abc"[pi])
        ax.set_title(b, fontsize=12, color=c, fontweight="bold")
        # término explícito = LHS de la Eq (3): δ(−∇·q̄V̄), idéntico a la fila 'total' de S16
        ax.set_xlabel(f"{XTERM[args.bias]}\n(residual | ACC)", fontsize=12)
    axes[0].set_ylabel(f"{flab}\n(residual | ACC)")

    # pooled row (CSV only): residuals on ACC over all cells, clusters = systems across basins
    A = np.array([float(r["acc"]) for r in rec])
    X = np.array([float(r[bcol]) for r in rec]); Y = np.array([float(r[fcol]) for r in rec])
    ex, ey = _resid(X, A), _resid(Y, A)
    lo, hi = ST.cluster_bootstrap_ci([r["system"] for r in rec],
                                     lambda k: ST.partial_corr(X[k], Y[k], A[k]), n_boot=N_BOOT, seed=SEED)
    stats.append(["POOLED", len(rec), len({r["system"] for r in rec}), float(np.corrcoef(ex, ey)[0, 1]),
                  lo, hi, float(np.polyfit(ex, ey, 1)[0])])
    tag = "" if (args.bias, args.fidelity) == ("mfc", "mech") else f"_{args.bias}_{args.fidelity}"
    mdir = C.data_dir("interim", cfg) / "metrics"
    _write(mdir / f"fig7_points{tag}.csv",
           ["system", "basin", "lead", "acc", bcol, fcol, lo_k, hi_k, "robust", "x_resid", "y_resid"], points)
    _write(mdir / f"fig7_stats{tag}.csv",
           ["basin", "n", "n_systems", "partial_r", "ci_lo", "ci_hi", "slope"], stats)

    # leave-one-system-out sensitivity of the partial r | ACC (per basin and pooled)
    full = {s[0]: s[3] for s in stats}
    loso = []
    for scope in BASINS + ("POOLED",):
        sub = rec if scope == "POOLED" else [r for r in rec if r["basin"] == scope]
        res = ST.leave_one_cluster_out([r["system"] for r in sub], [float(r[bcol]) for r in sub],
                                       [float(r[fcol]) for r in sub], [float(r["acc"]) for r in sub],
                                       n_boot=N_BOOT, seed=SEED)
        loso += [[scope, d, n, ns, r_, lo_, hi_, r_ - full[scope]] for d, n, ns, r_, lo_, hi_ in res]
    _write(mdir / f"fig7_loso{tag}.csv",
           ["basin", "dropped_system", "n", "n_systems", "partial_r", "ci_lo", "ci_hi", "delta_r"], loso)
    # leyenda COMPARTIDA fuera, una fila debajo de los tres paneles (sin recuadro), ítems mejorados
    handles = ([Line2D([], [], marker="o", color="0.5", ls="", ms=np.sqrt(LSZ[l]), label=f"lead {l}")
                for l in (1, 2, 3)] +
               [Line2D([], [], marker="o", mfc="0.35", mec="k", mew=1.0, ls="", ms=10,
                       label="filled: robust mech (95% CI ∌ 0)"),
                Line2D([], [], marker="o", mfc="none", mec="0.35", mew=2.2, ls="", ms=10,
                       label="open: CI crosses 0"),
                Line2D([], [], color="0.3", ls="--", label="partial fit | ACC")])
    fig.legend(handles=handles, loc="lower center", ncol=len(handles), fontsize=9,
               bbox_to_anchor=(0.5, -0.04), frameon=False, handletextpad=0.5, columnspacing=1.4)
    fig.subplots_adjust(bottom=0.20)
    # sin título embebido: el número de figura vive solo en el caption del manuscrito
    out = MP.figure_dir(args) / f"fig7_meanstate_bias_{args.bias}_{args.fidelity}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=args.dpi, bbox_inches="tight")
    print(f"OK -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
