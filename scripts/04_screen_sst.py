#!/usr/bin/env python
"""Cribado de skill de SST (D-10) sobre el cubo sistemas × cuencas × leads.

Lee los `processed` neutros, aplica el gate de significancia de campo de la ACC punto-a-punto
POR CUENCA (D-13, no AND), reporta el skill escalar continuo (índice de área) para el scatter
fidelidad↔ACC, y persiste:
  - data/interim/screening/sst_screening{,_nodetrend}.csv   (tabla plana, una fila por combo)
  - data/interim/screening/sst_masks{,_nodetrend}.nc        (máscara FDR por combo, para F4)

D-16 (revisado 2026-06-17, predecibilidad operativa): el **PRIMARIO es señal completa**
(sin filtrar, sin detrend) — el high-pass interanual queda descartado (acausal) y el detrend
lineal pasa a **suplemento de atribución**. Por defecto se corre el primario; `--detrend`
corre el suplemento. `--quick` reduce los surrogates para una prueba.

Uso:
    python scripts/04_screen_sst.py                 # PRIMARIO (señal completa, 1000 surrogates)
    python scripts/04_screen_sst.py --detrend       # suplemento de atribución (detrend ON)
    python scripts/04_screen_sst.py --quick         # 200 surrogates, prueba rápida
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import xarray as xr

from sahelsst import config as C
from sahelsst.analysis import screening as SC


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--detrend", dest="detrend", action="store_true", default=False,
                    help="suplemento de atribución (detrend ON); primario = señal completa")
    ap.add_argument("--n-surrogates", type=int, default=1000)
    ap.add_argument("--quick", action="store_true", help="200 surrogates (prueba)")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--systems", nargs="*", default=None, help="subconjunto de sistemas")
    args = ap.parse_args()

    cfg = C.load_config()
    n_surr = 200 if args.quick else args.n_surrogates
    suffix = "_detrend" if args.detrend else ""    # primario (señal completa) = sin sufijo

    out_dir = C.data_dir("interim", cfg) / "screening"
    out_dir.mkdir(parents=True, exist_ok=True)
    csv_path = out_dir / f"sst_screening{suffix}.csv"
    nc_path = out_dir / f"sst_masks{suffix}.nc"

    systems = args.systems or SC.list_systems(cfg)
    print(f"Cribado SST D-10 | detrend={args.detrend} | surrogates={n_surr} | "
          f"{len(systems)} sistemas × 3 cuencas × {len(cfg['forecast']['analysis_leads'])} leads")

    def progress(rec: SC.ScreenRecord) -> None:
        flag = "PASA" if rec.passes else "  - "
        print(f"  {flag} {rec.system:<16} {rec.basin:<6} L{rec.lead} "
              f"frac={rec.significant_fraction:5.2f} p={rec.field_pvalue:5.3f} "
              f"ACC_idx={rec.acc_index:+.2f} MSSS={rec.msss_index:+.2f}")

    records, masks = SC.screen_all(
        cfg, systems=systems, detrend=args.detrend,
        n_surrogates=n_surr, seed=args.seed, progress=progress,
    )

    fields = list(records[0].row().keys())
    with open(csv_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for r in records:
            w.writerow(r.row())

    xr.Dataset(masks).to_netcdf(nc_path)

    n_pass = sum(r.passes for r in records)
    print(f"\nResumen: {n_pass}/{len(records)} combinaciones pasan el gate por cuenca.")
    print(f"  tabla  -> {csv_path}")
    print(f"  máscaras-> {nc_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
