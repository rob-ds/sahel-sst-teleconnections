"""Descarga desde el Climate Data Store (CDS): hindcasts C3S + reanálisis ERA5.

El armado de peticiones (`*_jobs`, `build_*_request`) son funciones PURAS y se
testean sin red. La parte de I/O (`download_jobs`, `validate_netcdf`) importa
`cdsapi`/`xarray` de forma perezosa, para que los tests no requieran ni red ni
esas dependencias.

Granularidad: **un fichero por (variable[, nivel]); todos los años en el mismo
netcdf** (cada fichero = serie temporal completa de un campo). Para C3S se
descargan TODOS los leadtimes 1–6 de los start months mar–jun; el recorte a JAS
(leads 1 y 4) se hace en el preprocesado, así no dependemos aquí de la convención
exacta de leadtime. La descarga salta ficheros ya presentes (reanudable).
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from ..config import data_dir, load_config, study_years

# Nombres cortos para los ficheros (CDS usa nombres largos).
SHORT_NAMES = {
    "mean_sea_level_pressure": "msl",
    "sea_surface_temperature": "sst",
    "total_precipitation": "tp",
    "u_component_of_wind": "u",
    "v_component_of_wind": "v",
    "specific_humidity": "q",
}

# Leadtimes descargados (cubren JAS a leads 1 y 4 para cualquier start month mar–jun).
C3S_LEADTIMES = [1, 2, 3, 4, 5, 6]


@dataclass
class Job:
    """Una petición de descarga atómica (un campo, todos los años)."""
    source: str          # "c3s" | "era5"
    dataset: str         # id del dataset CDS
    request: dict        # cuerpo de la petición cdsapi
    out_path: Path       # destino del fichero
    label: str           # etiqueta legible (logs)
    note: str = ""       # aviso opcional


def _pressure_var_levels(varspec: list[dict]) -> list[tuple[str, int]]:
    """Aplana [{name, levels_hpa:[...]}] en pares (variable, nivel)."""
    return [(item["name"], lv) for item in varspec for lv in item["levels_hpa"]]


# --------------------------------------------------------------------------- #
# C3S — hindcasts estacionales (seasonal-monthly-{single,pressure}-levels)
# --------------------------------------------------------------------------- #
def build_c3s_request(
    centre: str,
    system: str,
    variable: str,
    years: list[int],
    start_months: list[int],
    leadtimes: list[int],
    product_type: str,
    data_format: str,
    pressure_level: int | None = None,
) -> dict:
    """Cuerpo de petición C3S seasonal-monthly para UNA variable (todos los años)."""
    req = {
        "originating_centre": centre,
        "system": str(system),
        "variable": [variable],
        "year": [str(y) for y in years],
        "month": [f"{m:02d}" for m in start_months],
        "leadtime_month": [str(l) for l in leadtimes],
        "product_type": [product_type] if isinstance(product_type, str) else list(product_type),
        "data_format": data_format,
    }
    if pressure_level is not None:
        req["pressure_level"] = [str(pressure_level)]
    return req


def c3s_jobs(cfg: dict | None = None) -> list[Job]:
    """Enumera los jobs C3S a partir del `forecast.pool` del config."""
    cfg = cfg or load_config()
    fc = cfg["forecast"]
    ds = fc["datasets"]
    single_vars = cfg["variables"]["download"]["single_level"]
    pressure_pairs = _pressure_var_levels(cfg["variables"]["download"]["pressure_level"])
    years = study_years(cfg)
    start_months = fc["start_months"]
    product_type = fc["product_type"]
    data_format = fc["data_format"]
    raw = data_dir("raw", cfg) / "c3s"

    jobs: list[Job] = []
    for entry in fc["pool"]:
        centre, system = entry["centre"], str(entry["system"])
        missing = set(entry.get("missing", []))
        tag = f"{centre}_s{system}"

        for var in single_vars:               # single-level: un fichero por variable
            if var in missing:
                continue
            req = build_c3s_request(centre, system, var, years, start_months,
                                    C3S_LEADTIMES, product_type, data_format)
            out = raw / f"{tag}_{SHORT_NAMES.get(var, var)}.nc"
            jobs.append(Job("c3s", ds["single_level"], req, out,
                            f"C3S {centre} s{system} {SHORT_NAMES.get(var, var)}"))

        for var, lv in pressure_pairs:         # pressure: un fichero por (variable, nivel)
            if var in missing:
                continue
            req = build_c3s_request(centre, system, var, years, start_months,
                                    C3S_LEADTIMES, product_type, data_format, pressure_level=lv)
            out = raw / f"{tag}_{SHORT_NAMES.get(var, var)}_{lv}.nc"
            jobs.append(Job("c3s", ds["pressure_level"], req, out,
                            f"C3S {centre} s{system} {SHORT_NAMES.get(var, var)}@{lv}"))
    return jobs


# --------------------------------------------------------------------------- #
# ERA5 — reanálisis (reanalysis-era5-{single,pressure}-levels-monthly-means)
# --------------------------------------------------------------------------- #
def build_era5_request(
    product_type: str,
    variable: str,
    months: list[str],
    years: list[int],
    time: list[str],
    data_format: str,
    download_format: str,
    pressure_level: int | None = None,
) -> dict:
    """Cuerpo de petición ERA5 monthly-means para UNA variable (todos los años)."""
    req = {
        "product_type": [product_type] if isinstance(product_type, str) else list(product_type),
        "variable": [variable],
        "year": [str(y) for y in years],
        "month": [f"{int(m):02d}" for m in months],
        "time": list(time),
        "data_format": data_format,
        "download_format": download_format,
    }
    if pressure_level is not None:
        req["pressure_level"] = [str(pressure_level)]
    return req


def era5_jobs(cfg: dict | None = None, *, include_reference: bool = False) -> list[Job]:
    """Enumera los jobs ERA5. `include_reference` añade SST/precip (solo referencia)."""
    cfg = cfg or load_config()
    r = cfg["reanalysis"]
    ds = r["datasets"]
    months, time = r["months"], r["time"]
    product_type = r["product_type"]
    data_format = r["data_format"]
    download_format = r.get("download_format", "unarchived")
    years = study_years(cfg)
    raw = data_dir("raw", cfg) / "era5"

    jobs: list[Job] = []

    sl = list(r["variables"]["single_level"]["core"])
    if include_reference:
        sl += list(r["variables"]["single_level"].get("reference_only", []))
    for var in sl:                              # single-level: un fichero por variable
        req = build_era5_request(product_type, var, months, years, time,
                                 data_format, download_format)
        out = raw / "single_level" / f"era5_{SHORT_NAMES.get(var, var)}.nc"
        jobs.append(Job("era5", ds["single_level"], req, out, f"ERA5 {SHORT_NAMES.get(var, var)}"))

    for var, lv in _pressure_var_levels(r["variables"]["pressure_level"]):
        req = build_era5_request(product_type, var, months, years, time,
                                 data_format, download_format, pressure_level=lv)
        out = raw / "pressure_level" / f"era5_{SHORT_NAMES.get(var, var)}_{lv}.nc"
        jobs.append(Job("era5", ds["pressure_level"], req, out,
                        f"ERA5 {SHORT_NAMES.get(var, var)}@{lv}"))
    return jobs


# --------------------------------------------------------------------------- #
# I/O (import perezoso de cdsapi / xarray)
# --------------------------------------------------------------------------- #
def validate_netcdf(path: Path) -> tuple[bool, str]:
    """Comprueba que un NetCDF descargado abre y decodifica dims/variables."""
    try:
        import xarray as xr
    except ImportError:
        return False, "xarray no disponible para validar"
    try:
        with xr.open_dataset(path) as dsx:
            data_vars = list(dsx.data_vars)
            dims = dict(dsx.sizes)
            if not data_vars:
                return False, f"sin variables de datos (dims={dims})"
            if any(n == 0 for n in dims.values()):
                return False, f"dimensión vacía: {dims}"
            return True, f"vars={data_vars} dims={dims}"
    except Exception as exc:  # noqa: BLE001 — queremos el motivo exacto
        return False, f"no decodifica: {type(exc).__name__}: {exc}"


def download_jobs(
    jobs: list[Job],
    *,
    skip_existing: bool = True,
    validate_first: bool = True,
    continue_on_error: bool = True,
    limit: int | None = None,
    dry_run: bool = False,
    log=print,
) -> tuple[list[Job], list[tuple[Job, str]]]:
    """Descarga una lista de jobs. Devuelve (descargados, fallidos).

    `validate_first`: tras bajar el PRIMER fichero con éxito, valida que abre bien
    antes de seguir (gate de formato netcdf "Experimental"); si falla, ABORTA toda
    la tanda (problema sistémico de formato/config).
    `continue_on_error`: los fallos POSTERIORES (p.ej. un sistema sin cierta variable
    -> MarsNoDataError) se registran y se continúa; se resumen al final.
    """
    pending = [j for j in jobs if not (skip_existing and j.out_path.exists())]
    skipped = len(jobs) - len(pending)
    if limit is not None:
        pending = pending[:limit]
    log(f"Jobs: {len(jobs)} totales · {skipped} ya presentes · {len(pending)} a descargar"
        + (f" (limit={limit})" if limit else ""))

    if dry_run:
        for j in pending:
            log(f"  [dry] {j.label} -> {j.out_path}" + (f"  ({j.note})" if j.note else ""))
        return [], []

    import cdsapi  # perezoso

    client = cdsapi.Client()
    done: list[Job] = []
    failed: list[tuple[Job, str]] = []
    validated = False
    for i, j in enumerate(pending):
        j.out_path.parent.mkdir(parents=True, exist_ok=True)
        log(f"[{i + 1}/{len(pending)}] {j.label}" + (f"  ({j.note})" if j.note else ""))
        tmp = j.out_path.with_suffix(j.out_path.suffix + ".part")
        try:
            client.retrieve(j.dataset, j.request).download(str(tmp))
            tmp.replace(j.out_path)  # rename atómico: solo queda el fichero si completó
        except Exception as exc:  # noqa: BLE001
            tmp.unlink(missing_ok=True)
            msg = str(exc).splitlines()[0]
            failed.append((j, msg))
            log(f"  ✗ FALLO: {msg}")
            if not continue_on_error:
                raise
            continue
        done.append(j)

        if validate_first and not validated:        # gate de formato en el 1er éxito
            ok, msg = validate_netcdf(j.out_path)
            if not ok:
                raise RuntimeError(
                    f"Gate de validación FALLÓ en el primer fichero ({j.out_path}): {msg}. "
                    f"Aborto antes de la descarga masiva. Revisa data_format (¿netcdf vs grib?)."
                )
            log(f"  ✓ validación OK: {msg}")
            validated = True

    log(f"Resumen: {len(done)} descargados · {skipped} ya presentes · {len(failed)} fallidos")
    for j, msg in failed:
        log(f"  ✗ {j.label}: {msg}")
    return done, failed
