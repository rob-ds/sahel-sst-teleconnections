#!/usr/bin/env python
"""F? (D-19 / amplitud) — ¿la baja amplitud (σ-ratio<1), p.ej. en MED, es UNDERCONFIDENCE (paradoja
señal-ruido) y no un fallo de fidelidad? → Ratio of Predictable Components (RPC).

Eade et al. 2014 / Scaife & Smith 2018. Por (sistema, cuenca, lead), con los índices POR MIEMBRO de
SST de cuenca (processed/c3s/<sys>_sst_idx_members.nc):
    σ_em   = std_año(ensemble mean)
    σ_mem  = sqrt(media_m var_año(miembro))           # varianza total de un miembro (señal+ruido)
    PC     = σ_em / σ_mem                              # componente predecible del MODELO
    ACC    = corr(ensemble mean, obs)
    σ-ratio= σ_em / σ_obs                              # amplitud del Taylor
    RPC    = ACC / PC                                  # >1 ⇒ underconfident; <1 ⇒ overconfident
σ_em sobreestima la señal por ensemble finito (var_em = σ_s² + σ_e²/N) ⇒ PC sesgado alto ⇒ RPC
CONSERVADOR (si RPC>1 con esto, corregido es aún mayor). IC por bootstrap de años (n=1000, seed 0):
por celda (años propios) y mediana de cuenca (remuestreo COMPARTIDO sobre el periodo común).
Obs SST index recomputado como en el Taylor.

Uso:  conda run -n sahelsst python scripts/28_rpc_amplitude.py
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import xarray as xr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from sahelsst import config as C
from sahelsst.analysis import screening as SC
from sahelsst.preprocess import pipeline as P

BASINS = ("PAC", "ATL", "MED")
REGION = {"PAC": "ETPAC", "ATL": "ETATL", "MED": "MED"}
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}
BMK = {"PAC": "o", "ATL": "s", "MED": "^"}
LSZ = {1: 130, 2: 80, 3: 45}
LEADS = (1, 2, 3)
NBOOT = 1000


def _obs_idx(cfg, basin):
    spec = SC.basin_spec(cfg, basin)
    o = SC.crop_basin(SC.load_obs_sst(cfg), spec)
    return P.region_mean(o, spec["box"], spec.get("excludes"))


def _rpc(xm, ov):
    """RPC, ACC, PC, σ-ratio de un bloque (member, year) vs obs (year)."""
    em = np.nanmean(xm, axis=0)
    s_em = np.nanstd(em, ddof=1)
    s_mem = np.sqrt(np.nanmean(np.nanvar(xm, axis=1, ddof=1)))
    s_obs = np.nanstd(ov, ddof=1)
    if not (s_em > 0 and s_mem > 0 and s_obs > 0):
        return None
    acc = float(np.corrcoef(em, ov)[0, 1])
    pc = s_em / s_mem
    return dict(acc=acc, pc=pc, rpc=acc / pc, sigma_ratio=s_em / s_obs)


def main() -> int:
    cfg = C.load_config()
    proc = C.data_dir("processed", cfg)
    systems = SC.list_systems(cfg)
    obs = {b: _obs_idx(cfg, b) for b in BASINS}

    rec = []; blocks = {b: [] for b in BASINS}   # blocks: (xm, ov) por cuenca para bootstrap común
    for s in systems:
        p = proc / "c3s" / f"{s}_sst_idx_members.nc"
        if not p.exists():
            continue
        da = xr.open_dataset(p)["sst_index"]
        for b in BASINS:
            if REGION[b] not in da["region"].values:
                continue
            for ld in LEADS:
                x = da.sel(region=REGION[b], lead=ld)
                o = obs[b]
                yrs = np.intersect1d(x["year"].values, o["year"].values)
                if len(yrs) < 8:
                    continue
                xm = x.sel(year=yrs).values; ov = o.sel(year=yrs).values
                pt = _rpc(xm, ov)
                if pt is None:
                    continue
                # IC por celda (bootstrap de años propios)
                rng = np.random.default_rng(0); nyr = len(yrs); boot = []
                for _ in range(NBOOT):
                    idx = rng.integers(0, nyr, nyr)
                    r = _rpc(xm[:, idx], ov[idx])
                    if r:
                        boot.append(r["rpc"])
                lo, hi = np.nanpercentile(boot, [2.5, 97.5])
                rec.append(dict(system=s, basin=b, lead=ld, N=int(xm.shape[0]), **pt,
                                rpc_lo=lo, rpc_hi=hi))
                blocks[b].append((xm, ov, yrs))

    out = C.data_dir("interim", cfg) / "metrics" / "rpc_amplitude.csv"
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["system", "basin", "lead", "N", "acc", "pc", "rpc",
                                           "sigma_ratio", "rpc_lo", "rpc_hi"])
        w.writeheader(); w.writerows(rec)
    print(f"-> {out}   (n={len(rec)})\n")

    # IC de la MEDIANA de cuenca con remuestreo de años COMPARTIDO (periodo común 24 años)
    bstat = {}
    for b in BASINS:
        cells = [(xm, ov) for xm, ov, yrs in blocks[b] if len(yrs) == 24]
        rng = np.random.default_rng(0); meds = []
        for _ in range(NBOOT):
            idx = rng.integers(0, 24, 24)
            vals = [_rpc(xm[:, idx], ov[idx]) for xm, ov in cells]
            vals = [v["rpc"] for v in vals if v]
            if vals:
                meds.append(np.median(vals))
        bstat[b] = (np.percentile(meds, 2.5), np.percentile(meds, 97.5))

    print(f"{'cuenca':7s} {'n':>3s} {'ACC':>6s} {'σ-ratio':>8s} {'PC':>6s} {'RPC':>6s} "
          f"{'med RPC 95% CI':>16s}  {'RPC>1*':>7s} {'RPC<1*':>7s}")
    med = lambda sub, k: np.median([r[k] for r in sub])  # noqa: E731
    for b in BASINS + ("POOLED",):
        sub = rec if b == "POOLED" else [r for r in rec if r["basin"] == b]
        if not sub:
            continue
        ci = bstat.get(b, (float("nan"), float("nan")))
        nuc = sum(1 for r in sub if r["rpc_lo"] > 1)     # robustamente underconfident
        noc = sum(1 for r in sub if r["rpc_hi"] < 1)     # robustamente overconfident
        print(f"{b:7s} {len(sub):3d} {med(sub,'acc'):+6.2f} {med(sub,'sigma_ratio'):8.2f} "
              f"{med(sub,'pc'):6.2f} {med(sub,'rpc'):6.2f}  [{ci[0]:+.2f},{ci[1]:+.2f}]  "
              f"{nuc:3d}/{len(sub):<2d}  {noc:3d}/{len(sub):<2d}")
    print("\n* IC95 por celda entero >1 (under) o <1 (over).  Lectura: ATL overconfident ROBUSTO "
          "(amplitud OK, señal que no verifica = fallo de fidelidad); MED RPC≈1 con σ-ratio bajo "
          "(amplitud calibrable, teleconexión real amortiguada); PAC calibrado.")

    # ---- figura: σ-ratio (amplitud) vs RPC (calibración) con los tres regímenes ----
    fig, ax = plt.subplots(figsize=(8.6, 7.2))
    ax.axhline(1, color="0.5", lw=1.0, ls="--", zorder=1)
    ax.axvline(1, color="0.5", lw=1.0, ls=":", zorder=1)
    ax.axvspan(0.0, 0.8, color="#9c3324", alpha=0.05, zorder=0)     # déficit de amplitud
    for r in rec:
        ax.scatter(r["sigma_ratio"], r["rpc"], marker=BMK[r["basin"]], s=LSZ[r["lead"]],
                   facecolor=COL[r["basin"]], edgecolors="none", alpha=0.45, zorder=2)
    for b in BASINS:                                 # mediana de cuenca + IC95 de la mediana
        sub = [r for r in rec if r["basin"] == b]
        mx, my = med(sub, "sigma_ratio"), med(sub, "rpc")
        lo, hi = bstat[b]
        ax.errorbar(mx, my, yerr=[[my - lo], [hi - my]], fmt=BMK[b], ms=15, mfc=COL[b],
                    mec="0.2", mew=1.3, ecolor="0.2", elinewidth=1.4, capsize=4, zorder=5)
    ax.text(0.30, 1.42, "MED — amplitude low, RPC≈1\n→ real but damped, CALIBRATABLE",
            fontsize=8.5, color=COL["MED"], ha="left", va="bottom", fontweight="bold")
    ax.text(0.74, 0.46, "ATL — overconfident (RPC robustly <1)\namplitude OK but signal "
            "doesn't verify → genuine failure", fontsize=8.5, color=COL["ATL"], ha="left",
            va="top", fontweight="bold")
    ax.text(1.19, 0.96, "PAC — calibrated,\nfull amplitude", fontsize=8.5, color=COL["PAC"],
            ha="left", va="top", fontweight="bold")
    ax.text(0.40, 0.24, "amplitude deficit (σ-ratio<0.8)", fontsize=7.5, color="#9c3324",
            ha="center", style="italic")
    ax.set_xlabel("amplitude  σ-ratio  =  σ(ensemble mean) / σ(obs)", fontsize=10)
    ax.set_ylabel("RPC  =  ACC / predictable component   (>1 underconfident, <1 overconfident)",
                  fontsize=10)
    ax.set_ylim(0.2, 1.8)
    leg = ([Line2D([], [], marker=BMK[b], color=COL[b], ls="", label=b) for b in BASINS] +
           [Line2D([], [], marker="o", color="0.5", ls="", ms=np.sqrt(LSZ[l]) * 0.7,
                   label=f"lead {l}") for l in LEADS] +
           [Line2D([], [], marker="o", color="0.2", mfc="0.6", ls="", ms=12,
                   label="basin median ± 95% CI")])
    ax.legend(handles=leg, fontsize=8, loc="upper right", frameon=True, framealpha=0.92, ncol=2)
    ax.set_title("SST-index amplitude (σ-ratio) vs predictable-component ratio (RPC; signal-to-noise)\n"
                 "MED: low amplitude but RPC≈1 → calibratable (supports D-19);  "
                 "ATL: amplitude OK but overconfident → genuine failure", fontsize=10)
    fig.tight_layout()
    fout = C.repo_root() / "figures" / "diagnostic" / "fig4_rpc_amplitude.png"
    fout.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(fout, dpi=130)
    print(f"OK -> {fout}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
