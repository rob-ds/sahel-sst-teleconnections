#!/usr/bin/env python3
"""Preprocesado (D-9 / D-16): crudo → `processed` NEUTRO (CF-NetCDF).

Orquesta adaptadores + pipeline uniforme por `(dataset, variable[, nivel], lead)`. Resumible
(salta lo ya presente). Requiere el env `sahelsst` (xesmf/windspharm) para ejecutar de verdad;
`--dry-run` (enumeración) funciona en `base`.

ESTADO: esqueleto (2026-06-16). La enumeración de jobs y el flujo están definidos; partes del
procesado dependen de TODOs en `adapters`/`pipeline` (calendario NorCPM, unidades, regrid/derivados)
que se completan/testean con el env creado.

Ejemplos:
    python scripts/03_preprocess.py --dry-run
    conda run -n sahelsst python scripts/03_preprocess.py --source oisst
    conda run -n sahelsst python scripts/03_preprocess.py --source c3s --var sst
"""
from __future__ import annotations

import argparse
import sys
from dataclasses import dataclass
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from sahelsst.config import data_dir, load_config, study_years  # noqa: E402
from sahelsst.preprocess import model as M                       # noqa: E402
from sahelsst.preprocess import adapters as A                    # noqa: E402
from sahelsst.preprocess import pipeline as P                    # noqa: E402


@dataclass
class PreJob:
    dataset: str            # c3s | era5 | oisst | gpcc | norcpm1
    canon_var: str          # sst|tp|msl|u|v|q|olr
    level: int | None
    lead: int | None        # None para obs/reanálisis
    out_path: Path
    label: str


def _processed_dir(cfg) -> Path:
    return data_dir("processed", cfg)


def enumerate_jobs(cfg, source: str) -> list[PreJob]:
    """Enumera los `processed` esperados a partir del config (cubo D-13/D-16).

    Forecast (c3s/norcpm1): un fichero por (sistema, variable[,nivel], lead).
    Obs/reanálisis (era5/oisst/gpcc): un fichero por variable[,nivel] (sin lead).
    """
    out = _processed_dir(cfg)
    leads = cfg["forecast"].get("analysis_leads", list(M.ANALYSIS_LEADS))
    jobs: list[PreJob] = []

    # --- Forecast: C3S (pool) + NorCPM1 ---
    if source in ("c3s", "all"):
        for entry in cfg["forecast"]["pool"]:
            tag = f"{entry['centre']}_s{entry['system']}"
            # `missing` en config usa nombres largos → normalizar a canónicos
            missing = {M.CANON_FROM_DOWNLOAD.get(m, m) for m in entry.get("missing", [])}
            for var, lev in _forecast_var_levels(cfg):
                if var in missing:
                    continue
                for lead in leads:
                    name = f"{tag}_{var}{'' if lev is None else f'_{lev}'}_lead{lead}.nc"
                    jobs.append(PreJob("c3s", var, lev, lead, out / "c3s" / name,
                                       f"C3S {tag} {var}{'' if lev is None else f'@{lev}'} lead{lead}"))
    if source in ("norcpm1", "all"):
        for var, lev in _forecast_var_levels(cfg):
            for lead in leads:
                name = f"norcpm1_{var}{'' if lev is None else f'_{lev}'}_lead{lead}.nc"
                jobs.append(PreJob("norcpm1", var, lev, lead, out / "norcpm1" / name,
                                   f"NorCPM1 {var}{'' if lev is None else f'@{lev}'} lead{lead}"))

    # --- Obs / reanálisis (sin lead) ---
    if source in ("era5", "all"):
        for var, lev in _reanalysis_var_levels(cfg):
            name = f"era5_{var}{'' if lev is None else f'_{lev}'}.nc"
            jobs.append(PreJob("era5", var, lev, None, out / "era5" / name, f"ERA5 {var}"))
    if source in ("oisst", "all"):
        jobs.append(PreJob("oisst", "sst", None, None, out / "obs" / "oisst_sst.nc", "OISST sst"))
    if source in ("gpcc", "all"):
        jobs.append(PreJob("gpcc", "tp", None, None, out / "obs" / "gpcc_tp.nc", "GPCC tp"))
    return jobs


def _forecast_var_levels(cfg):
    """(canon_var, level|None) para forecasts, desde variables.download del config."""
    dl = cfg["variables"]["download"]
    pairs = [(M.CANON_FROM_DOWNLOAD.get(v, v), None) for v in dl["single_level"]]
    for item in dl["pressure_level"]:
        for lv in item["levels_hpa"]:
            pairs.append((M.CANON_FROM_DOWNLOAD.get(item["name"], item["name"]), lv))
    return pairs


def _reanalysis_var_levels(cfg):
    r = cfg["reanalysis"]["variables"]
    pairs = [(M.CANON_FROM_DOWNLOAD.get(v, v), None) for v in r["single_level"]["core"]]
    for item in r["pressure_level"]:
        for lv in item["levels_hpa"]:
            pairs.append((M.CANON_FROM_DOWNLOAD.get(item["name"], item["name"]), lv))
    return pairs


def _write_cf(da, job: PreJob) -> None:
    """Escribe el `processed` con atributos CF mínimos (anomalía física, neutra)."""
    meta = M.CANON.get(job.canon_var, {})
    da = da.rename(job.canon_var)
    da.attrs.update({"long_name": meta.get("long", job.canon_var),
                     "units": meta.get("units", da.attrs.get("units", "")),
                     "cell_methods": "year: anomaly (JAS mean, drift-corrected)",
                     "sahelsst_dataset": job.dataset})
    if job.level is not None:
        da = da.assign_coords(level=job.level)
        da["level"].attrs.update({"units": "hPa", "long_name": "pressure_level"})
    job.out_path.parent.mkdir(parents=True, exist_ok=True)
    da.to_dataset(name=job.canon_var).to_netcdf(job.out_path)


def process_job(job: PreJob, cfg) -> None:
    """Procesa UN job hasta su `processed` NEUTRO (anomalías físicas con deriva corregida).

    El detrend y la estandarización NO se aplican aquí (capa de análisis).
    """
    raw = data_dir("raw", cfg)
    y0, y1 = M.BASELINE

    if job.dataset == "oisst":
        da = A.adapt_oisst(raw / "oisst" / "sst.mon.mean.nc")
        da = P.extract_jas_obs(da).sel(year=slice(y0, y1))
        da = P.anomaly_drift(da)
        da = P.regrid_to_1deg(da, method="bilinear")
        _write_cf(da, job)
    elif job.dataset == "gpcc":
        files = sorted((raw / "gpcc").glob("full_data_monthly_v2022_*_10.nc"))
        da = A.adapt_gpcc(files)
        da = P.extract_jas_obs(da).sel(year=slice(y0, y1))
        da = P.anomaly_drift(da)
        da = P.regrid_to_1deg(da, method="conservative")  # TODO: bounds para conservative
        _write_cf(da, job)
    elif job.dataset == "era5":
        if job.level is None:
            path = raw / "era5" / "single_level" / f"era5_{job.canon_var}.nc"
        else:
            path = raw / "era5" / "pressure_level" / f"era5_{job.canon_var}_{job.level}.nc"
        da = A.adapt_era5(path, job.canon_var)
        da = P.extract_jas_obs(da).sel(year=slice(y0, y1))
        da = P.anomaly_drift(da)
        da = P.regrid_to_1deg(da, method="bilinear")
        _write_cf(da, job)
    else:
        # TODO: forecast (C3S/NorCPM1) y ERA5 — siguiente paso
        raise NotImplementedError(f"process_job: {job.dataset} pendiente")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", default="all",
                    choices=["c3s", "era5", "oisst", "gpcc", "norcpm1", "all"])
    ap.add_argument("--var", default=None, help="filtrar por variable canónica")
    ap.add_argument("--lead", type=int, default=None, help="filtrar por lead")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--no-skip", action="store_true")
    ap.add_argument("--limit", type=int, default=None)
    args = ap.parse_args()

    cfg = load_config()
    jobs = enumerate_jobs(cfg, args.source)
    if args.var:
        jobs = [j for j in jobs if j.canon_var == args.var]
    if args.lead is not None:
        jobs = [j for j in jobs if j.lead == args.lead]
    pending = [j for j in jobs if args.no_skip or not j.out_path.exists()]
    if args.limit:
        pending = pending[:args.limit]

    print(f"Fuente: {args.source} · {len(jobs)} jobs · {len(pending)} pendientes")
    if args.dry_run:
        for j in pending:
            print(f"  [dry] {j.label} -> {j.out_path}")
        return 0

    done, failed = 0, []
    for i, j in enumerate(pending):
        j.out_path.parent.mkdir(parents=True, exist_ok=True)
        print(f"[{i+1}/{len(pending)}] {j.label}")
        try:
            process_job(j, cfg)
            done += 1
        except Exception as exc:  # noqa: BLE001
            print(f"  ✗ {exc}")
            failed.append((j, str(exc)))
    print(f"Resumen: {done} OK · {len(failed)} fallidos")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
