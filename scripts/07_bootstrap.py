#!/usr/bin/env python
"""M4 — bootstrap de años (uniforme obs↔sistema) + flag de no-evaluable + scatters con IC.

Por celda (sistema, cuenca, lead) remuestrea los 24 años (emparejado obs↔sistema, ~1000
réplicas) y saca IC95 de: m1_structure (pattern-corr @ ÁfrOcc, PRIMARIA robusta), m1_response
(congruencia @ Sahel, complementaria), acc_index y r_uv.

Flag de NO-EVALUABLE (D-12 rev. 2026-06-17): por robustez del MODO OBSERVADO — una cuenca con
SCF de obs (modo 1) < SCF_MIN se marca como fidelidad no fiable (la teleconexión observada no es
un modo dominante; p.ej. tATL/NSC). Más defendible que la FDR del footprint (demasiado estricta).

Salida: data/interim/metrics/bootstrap{,_detrend}.csv (IC por celda) +
bootstrap_reps{,_detrend}.npz (valores POR RÉPLICA, necesarios para el IC de medias
multi-modelo: el sorteo de años es COMPARTIDO entre celdas, ver nota en `_cell_reps`) +
scatters central (Y=estructura) y complementario (Y=respuesta) con barras de error.

PRIMARIO = señal completa; `--detrend` = suplemento. `--quick` = 200 réplicas.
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
from sahelsst.analysis import screening as SC
from sahelsst.analysis import mca_teleconnection as MT

BASINS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}
MK = {1: "o", 2: "s", 3: "^"}
SCF_MIN = 0.70   # umbral de SCF de obs para considerar la cuenca evaluable (ATL 0.56 cae)


def _pct(a):
    return np.nanpercentile(a, [2.5, 50, 97.5])


def _cell_reps(job):
    """Bootstrap de una celda; devuelve los valores POR RÉPLICA de las 4 métricas.

    El sorteo de años es COMPARTIDO entre celdas: `bootstrap_fidelity` arranca su propio
    `default_rng(seed)` con el mismo seed y las 144 celdas tienen los mismos 24 años
    (1993–2016), así que la réplica b usa los MISMOS años en todos los sistemas. Eso es lo
    que permite promediar entre sistemas réplica a réplica y sacar el IC de la media
    multi-modelo (F6), no solo la media de los IC individuales.
    """
    system, basin, lead, detrend, nboot, seed = job
    cfg = C.load_config()
    bs = MT.bootstrap_fidelity(system, basin, lead, cfg=cfg, detrend=detrend,
                               n_boot=nboot, seed=seed)
    return system, basin, lead, bs          # float64: los percentiles del CSV se calculan aquí


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--detrend", action="store_true")
    ap.add_argument("--n-boot", type=int, default=1000)
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--systems", nargs="*", default=None)
    ap.add_argument("--jobs", type=int, default=1,
                    help="procesos en paralelo (compute-bound). IMPORTANTE: fija los hilos de BLAS "
                         "a 1 o cada worker abrirá tantos como núcleos y sobresuscribirá la CPU "
                         "(OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python ...)")
    ap.add_argument("--plot-only", action="store_true",
                    help="redibuja los scatters desde bootstrap{,_detrend}.csv (sin re-bootstrap)")
    args = ap.parse_args()

    cfg = C.load_config()
    nboot = 200 if args.quick else args.n_boot
    suffix = "_detrend" if args.detrend else ""
    mca_dir = C.data_dir("interim", cfg) / "mca"
    out_dir = C.data_dir("interim", cfg) / "metrics"
    out_dir.mkdir(parents=True, exist_ok=True)

    # SCF de obs (modo 1) por cuenca → evaluabilidad; acc_passes del cribado
    scal = list(csv.DictReader(open(mca_dir / f"mca_scalars{suffix}.csv")))
    obs_scf = {r["basin"]: float(r["scf"]) for r in scal
               if r["system"] == "obs" and r["mode"] == "1"}
    acc = {(r["system"], r["basin"], r["lead"]): r
           for r in csv.DictReader(open(C.data_dir("interim", cfg) / "screening"
                                        / f"sst_screening{suffix}.csv"))}

    csv_path = out_dir / f"bootstrap{suffix}.csv"

    if args.plot_only:
        # redibujar desde el CSV ya guardado (sin re-bootstrap); convertir tipos
        num = {"lead", "evaluable"}
        rows = []
        for r in csv.DictReader(open(csv_path)):
            row = {}
            for k, v in r.items():
                if k in ("system", "basin", "acc_passes"):
                    row[k] = v
                elif k in num:
                    row[k] = int(float(v))
                else:
                    row[k] = float(v)
            rows.append(row)
        print(f"M4 plot-only | detrend={args.detrend} | {len(rows)} celdas desde {csv_path.name}")
    else:
        systems = args.systems or SC.list_systems(cfg)
        leads = tuple(cfg["forecast"]["analysis_leads"])
        sst_obs = SC.load_obs_sst(cfg); pcp_obs = MT.load_obs_precip(cfg)
        print(f"M4 bootstrap | detrend={args.detrend} | nboot={nboot} | "
              f"{len(systems)}×{len(BASINS)}×{len(leads)} celdas")
        jobs = [(sy, b, ld, args.detrend, nboot, args.seed)
                for sy in systems for ld in leads for b in BASINS]
        reps = {}
        if args.jobs > 1:
            from concurrent.futures import ProcessPoolExecutor
            with ProcessPoolExecutor(max_workers=args.jobs) as ex:
                done = 0
                for system, basin, lead, bs in ex.map(_cell_reps, jobs):
                    reps[(system, basin, lead)] = bs
                    done += 1
                    if done % len(BASINS) == 0:
                        print(f"  {done}/{len(jobs)} celdas", flush=True)
        else:
            for job in jobs:
                system, basin, lead, bs = _cell_reps(job)
                reps[(system, basin, lead)] = bs
                print(f"  {system:<16} {basin} L{lead} hecho")

        rows = []
        for system in systems:
            for lead in leads:
                for basin in BASINS:
                    bs = reps[(system, basin, lead)]
                    row = dict(system=system, basin=basin, lead=lead,
                               evaluable=int(obs_scf.get(basin, 1.0) >= SCF_MIN),
                               obs_scf=obs_scf.get(basin, np.nan),
                               acc_passes=acc.get((system, basin, str(lead)), {}).get("passes", ""))
                    for k in ("m1_structure", "m1_response", "acc_index", "r_uv"):
                        lo, md, hi = _pct(bs[k])
                        row[f"{k}_lo"] = lo; row[f"{k}_med"] = md; row[f"{k}_hi"] = hi
                    rows.append(row)
        with open(csv_path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader(); w.writerows(rows)

        # valores por réplica (sorteo de años compartido) -> IC de medias multi-modelo
        npz = out_dir / f"bootstrap_reps{suffix}.npz"
        # float32 SOLO al almacenar (mitad de tamaño); los IC del CSV ya salieron de float64
        np.savez_compressed(npz, n_boot=nboot, seed=args.seed,
                            **{f"{sy}|{b}|{ld}|{k}": v.astype("float32")
                               for (sy, b, ld), bs in reps.items() for k, v in bs.items()})
        print(f"  réplicas -> {npz}")

    # --- scatters con IC ---
    figd = C.repo_root() / "figures" / "diagnostic"; figd.mkdir(parents=True, exist_ok=True)
    filt = "detrend (atribución)" if args.detrend else "señal completa (primario)"

    def _draw(yk, ylabel, fname, ylim):
        fig, ax = plt.subplots(figsize=(8.5, 6.5))
        for r in rows:
            ev = r["evaluable"] == 1
            x = r["acc_index_med"]; y = r[f"{yk}_med"]
            xerr = [[x - r["acc_index_lo"]], [r["acc_index_hi"] - x]]
            yerr = [[y - r[f"{yk}_lo"]], [r[f"{yk}_hi"] - y]]
            ax.errorbar(x, y, xerr=xerr, yerr=yerr, fmt="none",
                        ecolor=COL[r["basin"]], elinewidth=0.4,
                        alpha=0.35 if ev else 0.12, zorder=1)
            ax.scatter(x, y, c=COL[r["basin"]], marker=MK[r["lead"]], s=45,
                       alpha=0.9 if ev else 0.25,
                       edgecolors="k" if r["acc_passes"] == "True" else "none",
                       linewidths=0.5, zorder=3)
        ax.axhline(0, color="grey", lw=.6); ax.axvline(0, color="grey", lw=.6)
        ax.set_xlim(0, 1); ax.set_ylim(*ylim)
        ax.set_xlabel("ACC del índice de SST de cuenca (skill, D-10) — IC95")
        ax.set_ylabel(ylabel)
        ax.set_title(f"M3+M4: {ylabel.split('—')[0].strip()} vs skill — {filt}", fontsize=11)
        leg = ([Line2D([], [], marker="o", color=COL[b], ls="", label=b) for b in BASINS] +
               [Line2D([], [], marker=MK[l], color="0.4", ls="", label=f"lead {l}") for l in (1, 2, 3)] +
               [Line2D([], [], marker="o", mfc="0.6", mec="k", ls="", label="pasa gate"),
                Line2D([], [], marker="o", mfc="0.7", mec="none", alpha=0.25, ls="",
                       label=f"no evaluable (SCF_obs<{SCF_MIN})")])
        ax.legend(handles=leg, fontsize=8, ncol=2, loc="lower right")
        fig.savefig(figd / fname, dpi=130, bbox_inches="tight")

    # rango Y común [-1,1] en las 4 figuras (estructura y respuesta) para comparación visual
    _draw("m1_structure", "fidelidad de ESTRUCTURA @ÁfrOcc (M1, primaria) — IC95",
          f"scatter_M4_structure{suffix}.png", (-1, 1))
    _draw("m1_response", "fidelidad de RESPUESTA @Sahel (M1, complementaria) — IC95",
          f"scatter_M4_response{suffix}.png", (-1, 1))

    print(f"OK: {len(rows)} celdas → {csv_path}")
    print(f"  scatter estructura -> {figd / f'scatter_M4_structure{suffix}.png'}")
    print(f"  scatter respuesta  -> {figd / f'scatter_M4_response{suffix}.png'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
