#!/usr/bin/env python3
"""Preprocessing of the MOISTURE FLUX (qu, qv) — fixes the nonlinear calculation (bug 2026-06-22).

Moisture flux is NONlinear: (uq)' ≈ ū·q' + q̄·u' + u'q'. Computing it as a product of anomalies
(u'·q') —what `mechanism.build_field` did— gives only the 2nd-order eddy term and
**underestimates the moisture teleconnection** (ATL/MED). Here it is computed properly: q·u and
q·v on the FULL field (JAS mean, ensemble mean for forecasts) and THEN drift-corrected anomaly
+ regrid.

Persists:  processed/era5/era5_{qu,qv}_850.nc  and  processed/<ds>/<tag>_{qu,qv}_850_lead{L}.nc
(internal variable `qu`/`qv`), which `mechanism` loads for uvq850 and mfc850.

Reuses the machinery of `pipeline`/`adapters`. (TODO: merge into `03_preprocess` as a derived job.)

Usage:
    conda run -n sahelsst python scripts/03b_moisture_flux.py --source era5
    conda run -n sahelsst python scripts/03b_moisture_flux.py --source c3s --systems bom_s2
    conda run -n sahelsst python scripts/03b_moisture_flux.py --source all
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from sahelsst.config import data_dir, load_config, local_path
from sahelsst.preprocess import model as M
from sahelsst.preprocess import adapters as A
from sahelsst.preprocess import pipeline as P

LEVEL = 850


def _write(da, name, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    da.rename(name).assign_coords(level=LEVEL).to_dataset(name=name).to_netcdf(path)


def _obs(cfg, skip):
    raw = data_dir("raw", cfg); out = data_dir("processed", cfg) / "era5"
    y0, y1 = M.BASELINE
    sub = raw / "era5" / "pressure_level"
    outs = [out / f"era5_qu_{LEVEL}.nc", out / f"era5_qv_{LEVEL}.nc"]
    if skip and all(p.exists() for p in outs):
        print("  era5 qu/qv already exist → skip"); return
    u = P.extract_jas_obs(A.adapt_era5(sub / f"era5_u_{LEVEL}.nc", "u")).sel(year=slice(y0, y1))
    v = P.extract_jas_obs(A.adapt_era5(sub / f"era5_v_{LEVEL}.nc", "v")).sel(year=slice(y0, y1))
    q = P.extract_jas_obs(A.adapt_era5(sub / f"era5_q_{LEVEL}.nc", "q")).sel(year=slice(y0, y1))
    flux = P.moisture_flux(q, u, v)                       # qu, qv on the FULL field
    for name, p in (("qu", outs[0]), ("qv", outs[1])):
        a = P.regrid_to_1deg(P.anomaly_drift(flux[name]), method="bilinear")
        _write(a, name, p)
    print(f"  era5 qu/qv -> {out}")


def _forecast(tag, kind, cfg, skip):
    raw = data_dir("raw", cfg); out = data_dir("processed", cfg) / kind
    y0, y1 = M.BASELINE
    leads = tuple(cfg["forecast"].get("analysis_leads", list(M.ANALYSIS_LEADS)))
    outs = [out / f"{tag}_{n}_{LEVEL}_lead{L}.nc" for n in ("qu", "qv") for L in leads]
    if skip and all(p.exists() for p in outs):
        print(f"  {tag} qu/qv already exist → skip"); return

    def _load(var):
        if kind == "c3s":
            da = A.adapt_c3s(raw / "c3s" / f"{tag}_{var}_{LEVEL}.nc", var)
        else:
            nroot = local_path("norcpm1_raw")
            da = A.adapt_norcpm1(nroot, var, LEVEL)
        return P.extract_jas_by_lead(da).sel(year=slice(y0, y1)).mean(M.DIM_MEMBER, keep_attrs=True)

    u, v, q = _load("u"), _load("v"), _load("q")           # ensemble mean of the FULL field
    flux = P.moisture_flux(q, u, v)
    for name in ("qu", "qv"):
        a = P.regrid_to_1deg(P.anomaly_drift(flux[name]), method="bilinear")
        for L in leads:
            _write(a.sel(lead=L), name, out / f"{tag}_{name}_{LEVEL}_lead{L}.nc")
    print(f"  {tag} qu/qv -> {out}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", default="all", choices=["era5", "c3s", "norcpm1", "all"])
    ap.add_argument("--systems", nargs="*", default=None)
    ap.add_argument("--no-skip", action="store_true")
    args = ap.parse_args()
    cfg = load_config()
    skip = not args.no_skip

    if args.source in ("era5", "all"):
        print("era5 (obs):"); _obs(cfg, skip)

    fc = []
    if args.source in ("c3s", "all"):
        exclude = set(cfg["forecast"].get("analysis_exclude", []))
        for e in cfg["forecast"]["pool"]:
            tag = f"{e['centre']}_s{e['system']}"
            miss = {M.CANON_FROM_DOWNLOAD.get(m, m) for m in e.get("missing", [])}
            if tag in exclude or "q" in miss:           # ncep_s2 has no q_850 → no flux
                if "q" in miss:
                    print(f"  [no q850] {tag} → no flux (expected)")
                continue
            fc.append((tag, "c3s"))
    if args.source in ("norcpm1", "all"):
        fc.append(("norcpm1", "norcpm1"))
    if args.systems:
        fc = [(t, k) for t, k in fc if t in args.systems]

    print(f"forecast: {len(fc)} systems")
    for tag, kind in fc:
        try:
            _forecast(tag, kind, cfg, skip)
        except Exception as exc:  # noqa: BLE001
            print(f"  ✗ {tag}: {exc}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
