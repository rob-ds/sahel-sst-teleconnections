#!/usr/bin/env python3
"""Estado medio climatológico (ū, v̄, q̄ a 850) — para la descomposición del moisture budget.

La descomposición (uq)′ = V̄·δq + q̄·δV + δV·δq (Held&Soden06/Seager10) necesita el estado medio
V̄=(ū,v̄) y q̄ (climatología baseline del campo PLENO), que el preproceso NO persistió (solo anomalías).
Aquí se calcula: campo pleno JAS → (media de ensemble en forecasts) → media climatológica baseline →
regrid 1°. ECCC combinado = media de componentes.

Persiste:  processed/era5/era5_{ubar,vbar,qbar}_850.nc  y  .../{tag}_{ubar,vbar,qbar}_850_lead{L}.nc
(variable interna ubar/vbar/qbar). Solo sistemas con q850 (ncep fuera del budget de humedad).

Uso:  conda run -n sahelsst python scripts/03d_mean_state.py
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from sahelsst.config import data_dir, load_config, local_path
from sahelsst.preprocess import model as M
from sahelsst.preprocess import adapters as A
from sahelsst.preprocess import pipeline as P

LEVEL = 850
VARS = [("u", "ubar"), ("v", "vbar"), ("q", "qbar")]
ECCC = {"eccc_cansipsv3": ["eccc_s4", "eccc_s5"], "eccc_cansipsv2": ["eccc_s2", "eccc_s3"]}


def _save(da, name, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    da.rename(name).assign_coords(level=LEVEL).to_dataset(name=name).to_netcdf(path)


def _obs(cfg, skip):
    raw = data_dir("raw", cfg) / "era5" / "pressure_level"
    out = data_dir("processed", cfg) / "era5"; y0, y1 = M.BASELINE
    for var, bar in VARS:
        p = out / f"era5_{bar}_{LEVEL}.nc"
        if skip and p.exists():
            continue
        jas = P.extract_jas_obs(A.adapt_era5(raw / f"era5_{var}_{LEVEL}.nc", var))
        clim = jas.sel(year=slice(y0, y1)).mean("year", keep_attrs=True)
        _save(P.regrid_to_1deg(clim, method="bilinear"), bar, p)
    print("  era5 ✓")


def _fc_full_clim(tag_or_comps, kind, var, cfg):
    """Media climatológica baseline del campo PLENO (media de ensemble); ECCC = media de componentes."""
    raw = data_dir("raw", cfg); y0, y1 = M.BASELINE
    comps = ECCC.get(tag_or_comps, [tag_or_comps])
    clims = []
    for c in comps:
        if kind == "norcpm1":
            da = A.adapt_norcpm1(local_path("norcpm1_raw"), var, LEVEL)
        else:
            da = A.adapt_c3s(raw / "c3s" / f"{c}_{var}_{LEVEL}.nc", var)
        jas = P.extract_jas_by_lead(da).sel(year=slice(y0, y1)).mean(M.DIM_MEMBER, keep_attrs=True)
        clims.append(jas.mean("year", keep_attrs=True))          # media climatológica por lead
    return sum(clims) / len(clims)


def _forecast(tag, kind, cfg, leads, skip):
    out = data_dir("processed", cfg) / ("norcpm1" if kind == "norcpm1" else "c3s")
    outs = [out / f"{tag}_{bar}_{LEVEL}_lead{L}.nc" for _, bar in VARS for L in leads]
    if skip and all(p.exists() for p in outs):
        print(f"  {tag} ya existe → skip"); return
    for var, bar in VARS:
        clim = P.regrid_to_1deg(_fc_full_clim(tag, kind, var, cfg), method="bilinear")
        for L in leads:
            _save(clim.sel(lead=L), bar, out / f"{tag}_{bar}_{LEVEL}_lead{L}.nc")
    print(f"  {tag} ✓")


def main() -> int:
    cfg = load_config()
    leads = tuple(cfg["forecast"].get("analysis_leads", list(M.ANALYSIS_LEADS)))
    skip = True
    print("estado medio (ū, v̄, q̄ @850):")
    _obs(cfg, skip)
    excl = set(cfg["forecast"].get("analysis_exclude", []))
    fc = []
    for e in cfg["forecast"]["pool"]:
        tag = f"{e['centre']}_s{e['system']}"
        miss = {M.CANON_FROM_DOWNLOAD.get(m, m) for m in e.get("missing", [])}
        if tag in excl or "q" in miss:                 # excluidos (componentes ECCC, ukmo605) y ncep
            continue
        fc.append((tag, "c3s"))
    fc += [("eccc_cansipsv3", "c3s"), ("eccc_cansipsv2", "c3s"), ("norcpm1", "norcpm1")]
    for tag, kind in fc:
        try:
            _forecast(tag, kind, cfg, leads, skip)
        except Exception as exc:  # noqa: BLE001
            print(f"  ✗ {tag}: {exc}")
    print("OK — estado medio listo.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
