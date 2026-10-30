#!/usr/bin/env python
"""F10 (manuscrito) — cierre del lazo: la fidelidad del mecanismo gobierna la SKILL DE LLUVIA (D-25).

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

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from sahelsst import config as C
from sahelsst.plotting import maps as MP
from sahelsst.analysis import mechanism as ME

BAS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}
BMK = {"PAC": "o", "ATL": "s", "MED": "^"}
LSZ = {1: 130, 2: 80, 3: 45}                       # tamaño = lead (+ grande = - lag), como F6/F7/F9


def _plet(ax, lab):
    """Letra de panel (formato estándar F6–F9): caja blanca en la esquina superior izquierda."""
    ax.text(0.025, 0.975, f"({lab})", transform=ax.transAxes, va="top", ha="left", fontsize=13,
            fontweight="bold", zorder=10,
            bbox=dict(boxstyle="square,pad=0.25", fc="white", ec="0.4", lw=0.6))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--detrend", action="store_true",
                    help="S17: réplica detrend de F10 (cierre interanual; partición detrend-45)")
    MP.add_output_args(ap, 600)
    args = ap.parse_args()
    sfx = "_detrend" if args.detrend else ""
    part = "detrend-45" if args.detrend else "primary-45"
    cfg = C.load_config()
    M = C.data_dir("interim", cfg) / "metrics"
    a2 = pd.read_csv(M / f"acc_a2{sfx}.csv")
    large = pd.read_csv(M / f"mechanism{sfx}.csv")[["system", "basin", "lead", "mech_congruence"]].rename(
        columns={"mech_congruence": "large"})
    local = pd.read_csv(M / f"mechanism_local{sfx}.csv")[["system", "basin", "lead", "mfc850_congr"]].rename(
        columns={"mfc850_congr": "local"})
    acc = pd.read_csv(M / f"metrics{sfx}.csv")[["system", "basin", "lead", "acc_index"]]
    fid = large.merge(local, on=["system", "basin", "lead"])
    fid["fidelity"] = fid[["large", "local"]].mean(axis=1)
    df = (a2.merge(fid[["system", "basin", "lead", "fidelity"]], on=["system", "basin", "lead"])
            .merge(acc, on=["system", "basin", "lead"]))
    # robust cell = whole 95% CI of the COMBINED fidelity above zero (ME.is_robust, as F6/F7)
    boot = pd.read_csv(M / f"mechanism_boot_combined{sfx}.csv")[["system", "basin", "lead", "mean_lo"]]
    df = df.merge(boot, on=["system", "basin", "lead"], how="left")
    df["robust"] = ME.is_robust(df["mean_lo"])
    ME.check_join(fid, {f"mechanism{sfx}": large, f"mechanism_local{sfx}": local},
                  label=f"30 large x local{sfx}")
    ME.check_join(df, {f"acc_a2{sfx}": a2, "fidelity": fid, f"metrics{sfx}": acc},
                  label=f"30 skill x fidelity x metrics{sfx}")
    ME.check_coverage(df, boot, label=f"30 robustness lookup{sfx}",
                      name=f"mechanism_boot_combined{sfx}")

    # dump: acc_a2 over the plotted cells, per basin and pooled (source of the numbers in the text)
    stats = []
    for b in BAS + ("POOLED",):
        d = df if b == "POOLED" else df[df.basin == b]
        lo, hi = d.loc[d.acc_a2.idxmin()], d.loc[d.acc_a2.idxmax()]
        label = lambda r: f"{r.system} {r.basin} L{int(r.lead)}"  # noqa: E731
        stats.append(dict(basin=b, n=len(d), n_systems=d.system.nunique(),
                          mean_acc_a2=d.acc_a2.mean(), median_acc_a2=d.acc_a2.median(),
                          min_acc_a2=lo.acc_a2, min_cell=label(lo),
                          max_acc_a2=hi.acc_a2, max_cell=label(hi),
                          n_acc_a2_gt_0=int((d.acc_a2 > 0).sum())))
    stats_path = M / f"fig9_stats{sfx}.csv"
    pd.DataFrame(stats).to_csv(stats_path, index=False, float_format="%.17g")
    print(f"OK -> {stats_path}")
    prim = (pd.read_csv(M / "a2_skill_link.csv")
              .query(f"metric=='a2' and partition=='{part}'").set_index("scope"))

    plt.rcParams.update({"font.size": 11})
    fig, (axS, axB) = plt.subplots(1, 2, figsize=(13.6, 5.9),
                                   gridspec_kw=dict(width_ratios=[1.05, 1.0], wspace=0.18))
    fig.subplots_adjust(left=0.065, right=0.99, top=0.95, bottom=0.24)

    # (a) scatter fidelity -> rainfall skill (marcador = cuenca, tamaño = lead, estilo F7/F9;
    #     relleno = fidelidad combinada robusta (IC95 ∌ 0) / hueco = cruza 0)
    axS.grid(True, color="0.88", lw=0.6); axS.set_axisbelow(True)
    axS.axhline(0, color="0.55", lw=0.8, zorder=1)
    for b in BAS:
        d = df[df.basin == b]
        rob = d.robust.values
        # robusto = relleno color + borde oscuro; no robusto = relleno BLANCO opaco + borde de color
        # (blanco, no "none": a esta densidad un centro transparente deja ver lo de debajo = sucio)
        axS.scatter(d.fidelity, d.acc_a2, marker=BMK[b], s=[LSZ[l] for l in d.lead],
                    facecolor=[COL[b] if r else "white" for r in rob],
                    edgecolors=["0.25" if r else COL[b] for r in rob],
                    linewidths=[0.5 if r else 1.5 for r in rob], alpha=0.9, zorder=3)
        sl, ic = np.polyfit(d.fidelity, d.acc_a2, 1)     # recta a TODAS (universo del partial-r)
        xx = np.linspace(d.fidelity.min(), d.fidelity.max(), 30)
        axS.plot(xx, sl * xx + ic, color=COL[b], lw=2.4, zorder=4)
    axS.set_xlabel("mechanism fidelity  (congruence)", fontsize=12)
    axS.set_ylabel(r"rainfall skill   ACC($Z_\mathrm{sys}$, $Z_\mathrm{obs}$)", fontsize=12)
    txt = "partial $r\\,|\\,$ACC$_\\mathrm{SST}$\n" + "\n".join(
        [rf"{b}: {prim.loc[b].r_part:+.2f} [{prim.loc[b].r_part_lo:+.2f}, {prim.loc[b].r_part_hi:+.2f}]"
         for b in BAS]
        + [rf"pool: {prim.loc['POOLED'].r_part:+.2f} "
           rf"[{prim.loc['POOLED'].r_part_lo:+.2f}, {prim.loc['POOLED'].r_part_hi:+.2f}]"])
    axS.text(0.035, 0.885, txt, transform=axS.transAxes, va="top", ha="left", fontsize=9.5,
             bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="0.6", alpha=.93))
    axS.tick_params(labelsize=11)
    _plet(axS, "a")
    # leyenda BAJO el panel (a), como F7/F8/F9: cuenca + lead + relleno/hueco
    handles_a = ([Line2D([], [], marker=BMK[b], color=COL[b], ls="", ms=8, label=b) for b in BAS] +
                 [Line2D([], [], marker="o", color="0.5", ls="", ms=np.sqrt(LSZ[l]) * 0.7,
                         label=f"lead {l}") for l in (1, 2, 3)] +
                 [Line2D([], [], marker="o", mfc="0.35", mec="0.25", mew=0.7, ls="", ms=9,
                         label="filled: robust fidelity (CI ∌ 0)"),
                  Line2D([], [], marker="o", mfc="white", mec="0.35", mew=1.6, ls="", ms=9,
                         label="open: CI crosses 0")])
    axS.legend(handles=handles_a, fontsize=8.5, loc="upper center", bbox_to_anchor=(0.5, -0.13),
               ncol=4, frameon=False, handletextpad=.3, columnspacing=1.1, labelspacing=.4)

    # (b) unique-contribution bars
    groups = ["PAC", "ATL", "MED", "POOLED"]
    xp = np.arange(len(groups)); w = 0.38

    def err(col):
        return ([prim.loc[g][col] - prim.loc[g][col + "_lo"] for g in groups],
                [prim.loc[g][col + "_hi"] - prim.loc[g][col] for g in groups])

    axB.grid(True, axis="y", color="0.88", lw=0.6); axB.set_axisbelow(True)
    axB.axhline(0, color="0.4", lw=.8)
    axB.bar(xp - w / 2, [prim.loc[g].fid_g_sst for g in groups], w, yerr=err("fid_g_sst"),
            capsize=4, color="#2a7f62", ec="0.2", lw=.6, error_kw=dict(lw=1.2),
            label=r"fidelity $|$ ACC$_\mathrm{SST}$")
    axB.bar(xp + w / 2, [prim.loc[g].sst_g_fid for g in groups], w, yerr=err("sst_g_fid"),
            capsize=4, color="#c4c4c4", ec="0.2", lw=.6, error_kw=dict(lw=1.2),
            label=r"SST skill $|$ fidelity")
    axB.set_xticks(xp); axB.set_xticklabels(groups, fontsize=11)
    axB.set_ylabel("unique partial $r$", fontsize=12); axB.tick_params(labelsize=11)
    axB.legend(fontsize=9.5, loc="upper center", bbox_to_anchor=(0.5, -0.10), ncol=2,
               frameon=False, handletextpad=.4, columnspacing=1.4)
    # interpretación ("el aporte único del predictor colapsa a ~0") → caption / texto principal
    _plet(axB, "b")

    # nota de notación Z → al caption del manuscrito, no embebida en la figura
    fname = "figS17_rain_skill_detrend" if args.detrend else "fig10_rain_skill_closure"
    out = MP.figure_dir(args) / f"{fname}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=args.dpi, bbox_inches="tight")
    print(f"OK -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
