#!/usr/bin/env python
"""Bootstrap de años de la métrica de MECANISMO (IC95 por celda) — cierra el hueco de incertidumbre.

M4 (`07_bootstrap.py`) cubría footprint/skill/rUV pero NO el mecanismo. Aquí, por celda
(sistema, cuenca, lead), remuestrea los 24 años (uniforme obs↔sistema, 1000 réplicas;
`mechanism.bootstrap_mechanism`) y saca IC95 de mech_congruence y mech_pcorr. Marca si el IC
**cruza 0** (mecanismo no distinguible de cero → no fiable; clave para la afirmación "MED ~0").

Salida: data/interim/metrics/mechanism_boot{,_detrend}.csv (lo/med/hi + crosses_zero por celda).
PRIMARIO = señal completa; `--detrend` = suplemento. `--quick` = 200 réplicas.
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np

from sahelsst import config as C
from sahelsst.analysis import screening as SC
from sahelsst.analysis import mca_teleconnection as MT
from sahelsst.analysis import mechanism as ME

BASINS = ("PAC", "ATL", "MED")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--detrend", action="store_true")
    ap.add_argument("--local", action="store_true",
                    help="mecanismo de respuesta LOCAL (mechanism_sectors_local) en vez de gran escala")
    ap.add_argument("--n-boot", type=int, default=1000)
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--systems", nargs="*", default=None)
    args = ap.parse_args()

    cfg = C.load_config()
    nboot = 200 if args.quick else args.n_boot
    scale = "_local" if args.local else ""
    suffix = "_detrend" if args.detrend else ""
    out_dir = C.data_dir("interim", cfg) / "metrics"
    out_dir.mkdir(parents=True, exist_ok=True)

    systems = args.systems or SC.list_systems(cfg)
    leads = tuple(cfg["forecast"]["analysis_leads"])
    sst_obs = SC.load_obs_sst(cfg); pcp_obs = MT.load_obs_precip(cfg)
    print(f"Bootstrap mecanismo | escala={'local' if args.local else 'gran escala'} | "
          f"detrend={args.detrend} | nboot={nboot} | {len(systems)}×{len(BASINS)}×{len(leads)} celdas")

    rows = []
    for system in systems:
        for lead in leads:
            for basin in BASINS:
                if ME.missing_vars(system, lead, basin, cfg, local=args.local):
                    continue
                b = ME.bootstrap_mechanism(system, basin, lead, cfg=cfg, sst_obs=sst_obs,
                                           precip_obs=pcp_obs, detrend=args.detrend,
                                           n_boot=nboot, seed=args.seed, local=args.local)
                row = dict(system=system, basin=basin, lead=lead)
                for k in ("mech_congruence", "mech_pcorr"):
                    lo, md, hi = np.nanpercentile(b[k], [2.5, 50, 97.5])
                    row[f"{k}_lo"] = lo; row[f"{k}_med"] = md; row[f"{k}_hi"] = hi
                row["crosses_zero"] = int(row["mech_congruence_lo"] < 0 < row["mech_congruence_hi"])
                rows.append(row)
        print(f"  {system:<16} hecho")

    csv_path = out_dir / f"mechanism_boot{scale}{suffix}.csv"
    with open(csv_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)

    # resumen: fracción de celdas cuyo IC no cruza 0 (mecanismo significativo) por cuenca
    print(f"OK: {len(rows)} celdas -> {csv_path}")
    for basin in BASINS:
        sub = [r for r in rows if r["basin"] == basin]
        sig = sum(1 for r in sub if ME.is_robust(r["mech_congruence_lo"]))
        print(f"  {basin:6s}: {sig}/{len(sub)} robust cells (95% CI lower bound > 0)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
