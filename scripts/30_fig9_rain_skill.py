#!/usr/bin/env python
"""F9 (manuscrito) — cierre del lazo: la fidelidad del mecanismo gobierna la SKILL DE LLUVIA (D-25).

Figura propia de la closure (Results 3.7), dos paneles, sin número embebido (el nº va solo en el
caption). NO recomputa nada: lee los productos de `scripts/29_rain_skill_a2.py`.

  (a) scatter  fidelity → rainfall skill ACC(Z):  135 celdas sistema×cuenca×lead coloreadas por
      cuenca; recta por cuenca; caja con r parcial|ACC-SST e IC95 (cuenca + pooled).
  (b) barras de contribución única  fid|sst  vs  sst|fid  (PAC/ATL/MED/POOLED) con IC95 — el
      colapso de sst|fid pooled (~0, IC cruza 0) debe leerse a la primera.

NOTACIÓN: el coeficiente de expansión de RESPUESTA es **Z** (la literatura suele denotarlo V; aquí
Z para no confundir con el viento V). acc_a2 = corr_t(Z_sys proyectada sobre el faro obs, Z_obs).

Datos: data/interim/metrics/{acc_a2.csv, a2_skill_link.csv, mechanism.csv, mechanism_local.csv,
metrics.csv}.  Uso:  conda run -n sahelsst python scripts/30_fig9_rain_skill.py
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from sahelsst import config as C

BAS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}
BMK = {"PAC": "o", "ATL": "s", "MED": "^"}


def _plet(ax, lab):
    ax.text(0.035, 0.96, f"({lab})", transform=ax.transAxes, va="top", ha="left", fontsize=10,
            fontweight="bold", zorder=10, bbox=dict(boxstyle="square,pad=0.2", fc="white", ec="0.4"))


def main() -> int:
    cfg = C.load_config()
    M = C.data_dir("interim", cfg) / "metrics"
    a2 = pd.read_csv(M / "acc_a2.csv")
    large = pd.read_csv(M / "mechanism.csv")[["system", "basin", "lead", "mech_congruence"]].rename(
        columns={"mech_congruence": "large"})
    local = pd.read_csv(M / "mechanism_local.csv")[["system", "basin", "lead", "mfc850_congr"]].rename(
        columns={"mfc850_congr": "local"})
    acc = pd.read_csv(M / "metrics.csv")[["system", "basin", "lead", "acc_index"]]
    fid = large.merge(local, on=["system", "basin", "lead"])
    fid["fidelity"] = fid[["large", "local"]].mean(axis=1)
    df = (a2.merge(fid[["system", "basin", "lead", "fidelity"]], on=["system", "basin", "lead"])
            .merge(acc, on=["system", "basin", "lead"]))
    prim = (pd.read_csv(M / "a2_skill_link.csv")
              .query("metric=='a2' and partition=='primary-45'").set_index("scope"))

    plt.rcParams.update({"font.size": 9})
    fig, (axS, axB) = plt.subplots(1, 2, figsize=(7.48, 3.55),
                                   gridspec_kw=dict(width_ratios=[1.05, 1.0], wspace=0.28))
    fig.subplots_adjust(left=0.085, right=0.985, top=0.95, bottom=0.20)

    # (a) scatter fidelity -> rainfall skill
    axS.axhline(0, color="0.85", lw=.6)
    for b in BAS:
        d = df[df.basin == b]
        axS.scatter(d.fidelity, d.acc_a2, marker=BMK[b], s=16, facecolor=COL[b], edgecolors="none",
                    alpha=.55, zorder=3, label=b)
        sl, ic = np.polyfit(d.fidelity, d.acc_a2, 1)
        xx = np.linspace(d.fidelity.min(), d.fidelity.max(), 30)
        axS.plot(xx, sl * xx + ic, color=COL[b], lw=1.4, zorder=4)
    axS.set_xlabel("mechanism fidelity  (congruence)", fontsize=9)
    axS.set_ylabel(r"rainfall skill   ACC($Z_\mathrm{sys}$, $Z_\mathrm{obs}$)", fontsize=9)
    txt = "partial $r\\,|\\,$ACC$_\\mathrm{SST}$\n" + "\n".join(
        [rf"{b}: {prim.loc[b].r_part:+.2f} [{prim.loc[b].r_part_lo:+.2f}, {prim.loc[b].r_part_hi:+.2f}]"
         for b in BAS]
        + [rf"pool: {prim.loc['POOLED'].r_part:+.2f} "
           rf"[{prim.loc['POOLED'].r_part_lo:+.2f}, {prim.loc['POOLED'].r_part_hi:+.2f}]"])
    axS.text(0.96, 0.045, txt, transform=axS.transAxes, va="bottom", ha="right", fontsize=6.6,
             bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="0.6", alpha=.93))
    axS.legend(fontsize=7.5, loc="upper left", handletextpad=.2, borderpad=.3,
               labelspacing=.2, bbox_to_anchor=(0.10, 0.99))
    axS.tick_params(labelsize=8)
    _plet(axS, "a")

    # (b) unique-contribution bars
    groups = ["PAC", "ATL", "MED", "POOLED"]
    xp = np.arange(len(groups)); w = 0.38

    def err(col):
        return ([prim.loc[g][col] - prim.loc[g][col + "_lo"] for g in groups],
                [prim.loc[g][col + "_hi"] - prim.loc[g][col] for g in groups])

    axB.axhline(0, color="0.4", lw=.7)
    axB.bar(xp - w / 2, [prim.loc[g].fid_g_sst for g in groups], w, yerr=err("fid_g_sst"),
            capsize=3, color="#2a7f62", ec="0.2", lw=.5, error_kw=dict(lw=1.0),
            label=r"fidelity $|$ ACC$_\mathrm{SST}$")
    axB.bar(xp + w / 2, [prim.loc[g].sst_g_fid for g in groups], w, yerr=err("sst_g_fid"),
            capsize=3, color="#c4c4c4", ec="0.2", lw=.5, error_kw=dict(lw=1.0),
            label=r"SST skill $|$ fidelity")
    axB.set_xticks(xp); axB.set_xticklabels(groups, fontsize=8.5)
    axB.set_ylabel("unique partial $r$", fontsize=9); axB.tick_params(labelsize=8)
    axB.legend(fontsize=7.5, loc="upper right", handletextpad=.3, borderpad=.3, labelspacing=.2)
    axB.annotate("predictor's unique\nshare ≈ 0 (CI ∌ 0)", xy=(3 + w / 2, 0.17), xytext=(2.55, 0.66),
                 fontsize=6.6, color="0.35", ha="center",
                 arrowprops=dict(arrowstyle="->", color="0.5", lw=.8))
    _plet(axB, "b")

    fig.text(0.5, 0.025, r"$Z$ = response (rainfall) expansion coefficient; usually denoted $V$ in the "
             r"literature — here $Z$ to avoid clashing with the wind $\mathbf{V}$.",
             ha="center", fontsize=6.2, style="italic", color="0.4")

    out = C.repo_root() / "figures" / "diagnostic" / "fig9_rain_skill_closure.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=600, bbox_inches="tight")
    print(f"OK -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
