#!/usr/bin/env python3
"""Preprocesado (D-9 / D-16): crudo → `processed` NEUTRO (CF-NetCDF).

Orquesta adaptadores + pipeline uniforme. Resumible (salta lo ya presente). Requiere el env
`sahelsst` (xesmf/windspharm) para ejecutar; `--dry-run` (enumeración) funciona en `base`.

Jobs:
- Obs/reanálisis (era5/oisst/gpcc): uno por variable[,nivel] (sin lead) → un fichero.
- Forecast (c3s/norcpm1): uno por (sistema, variable[,nivel]); produce los 3 leads en UNA
  lectura del crudo, con media de ensemble, **spread** (M4) y, para SST/precip, **índices por
  miembro** `(member, lead, year, region)` (M4). El detrend/estandarización son de análisis.

Ejemplos:
    python scripts/03_preprocess.py --dry-run
    conda run -n sahelsst python scripts/03_preprocess.py --source oisst
    conda run -n sahelsst python scripts/03_preprocess.py --source c3s --var sst --limit 1
"""
from __future__ import annotations

import argparse
import sys
from dataclasses import dataclass, field
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from sahelsst.config import data_dir, load_config, local_path  # noqa: E402
from sahelsst.preprocess import model as M          # noqa: E402
from sahelsst.preprocess import adapters as A       # noqa: E402
from sahelsst.preprocess import pipeline as P       # noqa: E402

# Regiones con índice por miembro (M4): SST→cuencas, precip→Sahel.
_INDEX_REGIONS = {"sst": ("ETPAC", "ETATL", "MED"), "tp": ("SAHEL",)}


@dataclass
class PreJob:
    dataset: str            # c3s | era5 | oisst | gpcc | norcpm1
    canon_var: str          # sst|tp|msl|u|v|q
    level: int | None
    tag: str | None         # sistema forecast (p.ej. ecmwf_s51) | None (obs)
    out_path: Path          # obs: fichero; forecast: base (stem) para derivar *_lead{L}.nc
    label: str
    leads: tuple = field(default_factory=tuple)   # forecast: leads; () para obs

    @property
    def is_forecast(self) -> bool:
        return self.dataset in ("c3s", "norcpm1")

    def expected_outputs(self) -> list[Path]:
        if not self.is_forecast:
            return [self.out_path]
        stem = self.out_path.stem
        return [self.out_path.with_name(f"{stem}_lead{L}.nc") for L in self.leads]


def enumerate_jobs(cfg, source: str) -> list[PreJob]:
    out = data_dir("processed", cfg)
    leads = tuple(cfg["forecast"].get("analysis_leads", list(M.ANALYSIS_LEADS)))
    jobs: list[PreJob] = []

    # --- Forecast: C3S (pool) + NorCPM1 ---
    fc_sources = []
    if source in ("c3s", "all"):
        fc_sources += [("c3s", e["centre"], str(e["system"]), set(e.get("missing", [])))
                       for e in cfg["forecast"]["pool"]]
    if source in ("norcpm1", "all"):
        fc_sources += [("norcpm1", "norcpm1", None, set())]
    exclude = set(cfg["forecast"].get("analysis_exclude", []))
    for ds, centre, system, missing_raw in fc_sources:
        tag = "norcpm1" if ds == "norcpm1" else f"{centre}_s{system}"
        if tag in exclude:
            continue
        missing = {M.CANON_FROM_DOWNLOAD.get(m, m) for m in missing_raw}
        for var, lev in _forecast_var_levels(cfg):
            if var in missing:
                continue
            stem = f"{tag}_{var}" + ("" if lev is None else f"_{lev}")
            jobs.append(PreJob(ds, var, lev, tag, out / ds / f"{stem}.nc",
                               f"{tag} {var}{'' if lev is None else f'@{lev}'}", leads))

    # --- Obs / reanálisis (sin lead) ---
    if source in ("era5", "all"):
        for var, lev in _reanalysis_var_levels(cfg):
            name = f"era5_{var}{'' if lev is None else f'_{lev}'}.nc"
            jobs.append(PreJob("era5", var, lev, None, out / "era5" / name,
                               f"ERA5 {var}{'' if lev is None else f'@{lev}'}"))
    if source in ("oisst", "all"):
        jobs.append(PreJob("oisst", "sst", None, None, out / "obs" / "oisst_sst.nc", "OISST sst"))
    if source in ("gpcc", "all"):
        jobs.append(PreJob("gpcc", "tp", None, None, out / "obs" / "gpcc_tp.nc", "GPCC tp"))
    return jobs


def _forecast_var_levels(cfg):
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


def _cf_attrs(da, canon_var, dataset):
    meta = M.CANON.get(canon_var, {})
    da.attrs.update({"long_name": meta.get("long", canon_var),
                     "units": meta.get("units", da.attrs.get("units", "")),
                     "cell_methods": "year: anomaly (JAS mean, drift-corrected)",
                     "sahelsst_dataset": dataset})
    return da


def _write_obs(da, job: PreJob) -> None:
    da = _cf_attrs(da.rename(job.canon_var), job.canon_var, job.dataset)
    if job.level is not None:
        da = da.assign_coords(level=job.level)
    job.out_path.parent.mkdir(parents=True, exist_ok=True)
    da.to_dataset(name=job.canon_var).to_netcdf(job.out_path)


def _regrid_method(canon_var: str) -> str:
    return "conservative" if canon_var == "tp" else "bilinear"


def process_job(job: PreJob, cfg) -> None:
    """Procesa un job hasta sus `processed` NEUTROS (anomalías físicas con deriva corregida)."""
    raw = data_dir("raw", cfg)
    y0, y1 = M.BASELINE

    # ---------- Obs / reanálisis ----------
    if job.dataset == "oisst":
        da = A.adapt_oisst(raw / "oisst" / "sst.mon.mean.nc")
    elif job.dataset == "gpcc":
        da = A.adapt_gpcc(sorted((raw / "gpcc").glob("full_data_monthly_v2022_*_10.nc")))
    elif job.dataset == "era5":
        sub = "single_level" if job.level is None else "pressure_level"
        fn = f"era5_{job.canon_var}" + ("" if job.level is None else f"_{job.level}") + ".nc"
        da = A.adapt_era5(raw / "era5" / sub / fn, job.canon_var)
    elif job.dataset == "c3s":
        return _process_forecast(job, cfg, A.adapt_c3s(_c3s_path(raw, job), job.canon_var))
    elif job.dataset == "norcpm1":
        nroot = local_path("norcpm1_raw")
        if nroot is None:
            raise FileNotFoundError("falta 'norcpm1_raw' en paths.local.yaml")
        return _process_forecast(job, cfg, A.adapt_norcpm1(nroot, job.canon_var, job.level))
    else:
        raise ValueError(f"dataset desconocido: {job.dataset}")

    da = P.extract_jas_obs(da).sel(year=slice(y0, y1))
    da = P.anomaly_drift(da)
    da = P.regrid_to_1deg(da, method=_regrid_method(job.canon_var))
    _write_obs(da, job)


def _c3s_path(raw: Path, job: PreJob) -> Path:
    stem = f"{job.tag}_{job.canon_var}" + ("" if job.level is None else f"_{job.level}")
    return raw / "c3s" / f"{stem}.nc"


def _process_forecast(job: PreJob, cfg, da) -> None:
    """Forecast: 1 lectura → media+spread+índices por miembro, 3 leads escritos."""
    y0, y1 = M.BASELINE
    jas_m = P.extract_jas_by_lead(da)                    # (member, lead, year, lat, lon)
    jas_m = jas_m.sel(year=slice(y0, y1))
    emean = jas_m.mean(M.DIM_MEMBER, keep_attrs=True)
    spread = jas_m.std(M.DIM_MEMBER, keep_attrs=True)
    anom = P.anomaly_drift(emean)
    method = _regrid_method(job.canon_var)
    anom = P.regrid_to_1deg(anom, method=method)
    spread = P.regrid_to_1deg(spread, method=method)

    stem = job.out_path.stem
    job.out_path.parent.mkdir(parents=True, exist_ok=True)
    for L in job.leads:
        a = _cf_attrs(anom.sel(lead=L).rename(job.canon_var), job.canon_var, job.dataset)
        s = spread.sel(lead=L).rename(job.canon_var + "_spread")
        if job.level is not None:
            a = a.assign_coords(level=job.level); s = s.assign_coords(level=job.level)
        ds_out = a.to_dataset(name=job.canon_var)
        ds_out[job.canon_var + "_spread"] = s
        ds_out.to_netcdf(job.out_path.with_name(f"{stem}_lead{L}.nc"))

    # Índices por miembro (M4) solo para SST (cuencas) y precip (Sahel)
    if job.canon_var in _INDEX_REGIONS:
        regions = {}
        for name in _INDEX_REGIONS[job.canon_var]:
            r = cfg["regions"][name]
            regions[name] = {"box": r["box"], "excludes": r.get("exclude")}
        idx = P.member_indices(jas_m, regions)           # (member, lead, year, region)
        idx.to_dataset(name=f"{job.canon_var}_index").to_netcdf(
            job.out_path.with_name(f"{stem}_idx_members.nc"))


def _run_one(job: PreJob, cfg) -> tuple[bool, str]:
    """Worker (picklable): procesa un job y devuelve (ok, mensaje_error)."""
    try:
        process_job(job, cfg)
        return True, ""
    except Exception as exc:  # noqa: BLE001
        return False, str(exc)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", default="all",
                    choices=["c3s", "era5", "oisst", "gpcc", "norcpm1", "all"])
    ap.add_argument("--var", default=None)
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--no-skip", action="store_true")
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--jobs", type=int, default=1, help="procesos en paralelo (compute-bound)")
    args = ap.parse_args()

    cfg = load_config()
    jobs = enumerate_jobs(cfg, args.source)
    if args.var:
        jobs = [j for j in jobs if j.canon_var == args.var]
    pending = [j for j in jobs if args.no_skip or not all(p.exists() for p in j.expected_outputs())]
    if args.limit:
        pending = pending[:args.limit]

    print(f"Fuente: {args.source} · {len(jobs)} jobs · {len(pending)} pendientes")
    if args.dry_run:
        for j in pending:
            print(f"  [dry] {j.label} -> {len(j.expected_outputs())} fichero(s)")
        return 0

    done, failed = 0, []
    if args.jobs > 1 and len(pending) > 1:
        import multiprocessing as mp
        from concurrent.futures import ProcessPoolExecutor, as_completed
        # spawn: evita problemas de fork con ESMF/xesmf (regrid de JMA y similares)
        ctx = mp.get_context("spawn")
        with ProcessPoolExecutor(max_workers=args.jobs, mp_context=ctx) as ex:
            futs = {ex.submit(_run_one, j, cfg): j for j in pending}
            for fut in as_completed(futs):
                j = futs[fut]
                ok, err = fut.result()
                n = done + len(failed) + 1
                if ok:
                    done += 1
                    print(f"[{n}/{len(pending)}] OK  {j.label}", flush=True)
                else:
                    failed.append((j, err))
                    print(f"[{n}/{len(pending)}] ✗  {j.label}: {err}", flush=True)
    else:
        for i, j in enumerate(pending):
            print(f"[{i+1}/{len(pending)}] {j.label}", flush=True)
            ok, err = _run_one(j, cfg)
            if ok:
                done += 1
            else:
                print(f"  ✗ {err}", flush=True)
                failed.append((j, err))
    print(f"Resumen: {done} OK · {len(failed)} fallidos")
    for j, m in failed:
        print(f"  ✗ {j.label}: {m}")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
