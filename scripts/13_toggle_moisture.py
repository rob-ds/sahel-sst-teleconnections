#!/usr/bin/env python
"""Toggle de atribución: ¿el fallo de la teleconexión húmeda (ATL/MED) es la DINÁMICA o la HUMEDAD?

Para las dos cuencas de transporte de humedad (ATL, MED), sobre su caja de GRAN ESCALA, compara la
congruencia de circulación obs(ERA5)↔sistema de dos campos que solo difieren en `q`:
  - uvq850 = q·(u,v)  → flujo de humedad (con q) = el diagnóstico primario de gran escala.
  - uv850  =   (u,v)  → viento de bajo nivel (sin q) = la dinámica pura.
Si el viento se reproduce (congruencia alta) pero el flujo no (baja) → la culpa es la HUMEDAD.
Si ambos caen juntos → la dinámica también falla. PAC no entra (su vía es dinámica, no de humedad).

Salida: data/interim/metrics/toggle_moisture{,_detrend}.csv + figura scatter (X=viento, Y=flujo+q,
línea 1:1; debajo de la diagonal = añadir q degrada → humedad). Suplementario de atribución.

Uso:
    python scripts/13_toggle_moisture.py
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
from sahelsst.analysis import mechanism as ME

BASINS = ("ATL", "MED")                      # solo cuencas de humedad
COL = {"ATL": "#3a7ca5", "MED": "#e3a008"}
BMK = {"ATL": "s", "MED": "^"}
LSZ = {1: 130, 2: 80, 3: 45}
FIELDS = ["uvq850", "uv850"]                  # con q (flujo) / sin q (viento)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--detrend", action="store_true")
    ap.add_argument("--systems", nargs="*", default=None)
    args = ap.parse_args()

    cfg = C.load_config()
    suffix = "_detrend" if args.detrend else ""
    out_dir = C.data_dir("interim", cfg) / "metrics"; out_dir.mkdir(parents=True, exist_ok=True)
    systems = args.systems or SC.list_systems(cfg)
    leads = tuple(cfg["forecast"]["analysis_leads"])
    sst_obs = SC.load_obs_sst(cfg); pcp_obs = MT.load_obs_precip(cfg)

    # obs por cuenca y campo (gran escala), una vez
    obs = {b: {f: ME.source_patterns("obs", b, leads[0], cfg=cfg, sst_da=sst_obs,
                                     precip_da=pcp_obs, detrend=args.detrend, fields=[f])
               for f in FIELDS} for b in BASINS}
    print(f"toggle humedad | detrend={args.detrend} | {len(systems)}×{len(BASINS)}×{len(leads)}")

    rows = []
    for system in systems:
        for lead in leads:
            for basin in BASINS:
                if ME.missing_vars(system, lead, basin, cfg):   # uvq850 necesita q850 (ncep fuera)
                    continue
                sst_s = SC.load_sst(system, lead, cfg); pcp_s = MT.load_precip(system, lead, cfg)
                row = dict(system=system, basin=basin, lead=lead)
                for f in FIELDS:
                    sp = ME.source_patterns(system, basin, lead, cfg=cfg, sst_da=sst_s,
                                            precip_da=pcp_s, detrend=args.detrend, fields=[f])
                    row[f] = ME.compare_patterns(obs[basin][f], sp, [f])["mech_congruence"]
                rows.append(row)
        print(f"  {system:<16} hecho")

    csv_path = out_dir / f"toggle_moisture{suffix}.csv"
    with open(csv_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    print(f"OK: {len(rows)} celdas -> {csv_path}")
    for b in BASINS:
        sub = [r for r in rows if r["basin"] == b]
        dq = np.median([r["uv850"] for r in sub]); dwq = np.median([r["uvq850"] for r in sub])
        print(f"  {b}: viento(uv850) med={dq:+.2f} | flujo+q(uvq850) med={dwq:+.2f} | "
              f"degradación por q = {dq - dwq:+.2f}")

    # figura: X = viento (dinámica), Y = flujo+q; debajo de 1:1 = la humedad degrada
    filt = "detrend (atribución)" if args.detrend else "señal completa (primario)"
    fig, ax = plt.subplots(figsize=(7.2, 6.8))
    ax.plot([-1, 1], [-1, 1], ls=":", color="0.6", lw=1.0)
    for r in rows:
        ax.scatter(r["uv850"], r["uvq850"], c=COL[r["basin"]], marker=BMK[r["basin"]],
                   s=LSZ[r["lead"]], alpha=0.85, edgecolors="0.3", linewidths=0.5, zorder=3)
    ax.axhline(0, color="grey", lw=.6); ax.axvline(0, color="grey", lw=.6)
    ax.set_xlim(-1, 1); ax.set_ylim(-1, 1); ax.set_aspect("equal")
    ax.set_xlabel("congruencia del VIENTO uv₈₅₀ (dinámica, sin q)")
    ax.set_ylabel("congruencia del FLUJO uvq₈₅₀ (con q)")
    ax.set_title(f"Atribución dinámica vs humedad (ATL/MED) — {filt}", fontsize=11)
    ax.annotate("debajo de 1:1:\nañadir q DEGRADA\n→ la culpa es la humedad", xy=(0.45, -0.55),
                fontsize=8.5, color="0.3", ha="center")
    leg = ([Line2D([], [], marker=BMK[b], color=COL[b], ls="", label=b) for b in BASINS] +
           [Line2D([], [], marker="o", color="0.5", ls="", ms=np.sqrt(LSZ[l]),
                   label=f"lead {l}") for l in (1, 2, 3)])
    ax.legend(handles=leg, fontsize=8, loc="upper left")
    figd = C.repo_root() / "figures" / "diagnostic"; figd.mkdir(parents=True, exist_ok=True)
    out = figd / f"toggle_moisture{suffix}.png"
    fig.savefig(out, dpi=130, bbox_inches="tight")
    print(f"OK -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
