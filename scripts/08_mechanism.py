#!/usr/bin/env python
"""Paso B — M1 mecanística: congruencia de circulación obs(ERA5)↔sistema por celda.

Por celda (sistema, cuenca, lead) regresa los campos derivados del sector pre-registrado
(config.teleconnection_metrics.mechanism_sectors) sobre U del modo 1 (opción A) y compara con
obs (ERA5) por congruencia ponderada (signo+amplitud) y corr de patrón (estructura).

Campos: PAC χ200+viento divergente+mslp; ATL flujo humedad 850+mslp; MED vq850+q850+mslp.
χ200/viento divergente se derivan con `windspharm` sobre el campo global y se recortan al sector.

Salida: data/interim/metrics/mechanism{,_detrend}.csv (una fila por celda; columnas por campo
{field}_congr/{field}_pcorr + agregados mech_congruence/mech_pcorr). Obs por cuenca se precomputa
una vez y se reutiliza. PRIMARIO = señal completa; `--detrend` = suplemento de atribución.
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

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
    ap.add_argument("--systems", nargs="*", default=None)
    args = ap.parse_args()

    cfg = C.load_config()
    scale = "_local" if args.local else ""
    suffix = "_detrend" if args.detrend else ""
    out_dir = C.data_dir("interim", cfg) / "metrics"
    out_dir.mkdir(parents=True, exist_ok=True)

    systems = args.systems or SC.list_systems(cfg)
    leads = tuple(cfg["forecast"]["analysis_leads"])
    sst_obs = SC.load_obs_sst(cfg); pcp_obs = MT.load_obs_precip(cfg)
    print(f"M1-mecanismo | escala={'local' if args.local else 'gran escala'} | "
          f"detrend={args.detrend} | {len(systems)}×{len(BASINS)}×{len(leads)} celdas")

    # patrones de obs por cuenca (no dependen de sistema/lead) — precomputar una vez
    obs_pats = {b: ME.source_patterns("obs", b, leads[0], cfg=cfg, sst_da=sst_obs,
                                      precip_da=pcp_obs, detrend=args.detrend, local=args.local)
                for b in BASINS}
    print("  obs (ERA5) precomputado por cuenca")

    rows = []
    skipped = []
    for system in systems:
        for lead in leads:
            for basin in BASINS:
                miss = ME.missing_vars(system, lead, basin, cfg, local=args.local)
                if miss:
                    skipped.append((system, basin, lead, ",".join(miss)))
                    continue
                rows.append(ME.mechanism_cell(system, basin, lead, cfg=cfg,
                                              sst_obs=sst_obs, precip_obs=pcp_obs,
                                              detrend=args.detrend, obs_pats=obs_pats[basin],
                                              local=args.local))
        print(f"  {system:<16} hecho")
    for s, b, l, m in skipped:
        print(f"  [no evaluable] {s} {b} L{l}: falta {m}")

    # columnas = unión de todas las claves (cuencas con campos distintos)
    cols = []
    for r in rows:
        for k in r:
            if k not in cols:
                cols.append(k)
    csv_path = out_dir / f"mechanism{scale}{suffix}.csv"
    with open(csv_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader(); w.writerows(rows)
    print(f"OK: {len(rows)} celdas -> {csv_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
