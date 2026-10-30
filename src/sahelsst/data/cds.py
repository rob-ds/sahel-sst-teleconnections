"""Download from the Climate Data Store (CDS): C3S hindcasts + ERA5 reanalysis.

Request assembly (`*_jobs`, `build_*_request`) is PURE functions and is tested
offline. The I/O part (`download_jobs`, `validate_netcdf`) imports `cdsapi`/`xarray`
lazily, so tests require neither network nor those dependencies.

Granularity: **one file per (variable[, level]); all years in the same netcdf**
(each file = full time series of a field). For C3S, ALL leadtimes 1–6 of the
Mar–Jun start months are downloaded; cropping to JAS (leads 1 and 4) happens in
preprocessing, so we do not depend here on the exact leadtime convention. The
download skips files already present (resumable).
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from ..config import data_dir, load_config, study_years

# Short names for the files (CDS uses long names).
SHORT_NAMES = {
    "mean_sea_level_pressure": "msl",
    "sea_surface_temperature": "sst",
    "total_precipitation": "tp",
    "u_component_of_wind": "u",
    "v_component_of_wind": "v",
    "specific_humidity": "q",
}

# Downloaded leadtimes (cover JAS at leads 1 and 4 for any Mar–Jun start month).
C3S_LEADTIMES = [1, 2, 3, 4, 5, 6]


@dataclass
class Job:
    """An atomic download request (one field, all years)."""
    source: str          # "c3s" | "era5"
    dataset: str         # CDS dataset id
    request: dict        # cdsapi request body
    out_path: Path       # file destination
    label: str           # readable label (logs)
    note: str = ""       # optional notice


def _pressure_var_levels(varspec: list[dict]) -> list[tuple[str, int]]:
    """Flattens [{name, levels_hpa:[...]}] into (variable, level) pairs."""
    return [(item["name"], lv) for item in varspec for lv in item["levels_hpa"]]


# --------------------------------------------------------------------------- #
# C3S — seasonal hindcasts (seasonal-monthly-{single,pressure}-levels)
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
    """C3S seasonal-monthly request body for ONE variable (all years)."""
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
    """Lists the C3S jobs from the config's `forecast.pool`."""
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

        for var in single_vars:               # single-level: one file per variable
            if var in missing:
                continue
            req = build_c3s_request(centre, system, var, years, start_months,
                                    C3S_LEADTIMES, product_type, data_format)
            out = raw / f"{tag}_{SHORT_NAMES.get(var, var)}.nc"
            jobs.append(Job("c3s", ds["single_level"], req, out,
                            f"C3S {centre} s{system} {SHORT_NAMES.get(var, var)}"))

        for var, lv in pressure_pairs:         # pressure: one file per (variable, level)
            if var in missing:
                continue
            req = build_c3s_request(centre, system, var, years, start_months,
                                    C3S_LEADTIMES, product_type, data_format, pressure_level=lv)
            out = raw / f"{tag}_{SHORT_NAMES.get(var, var)}_{lv}.nc"
            jobs.append(Job("c3s", ds["pressure_level"], req, out,
                            f"C3S {centre} s{system} {SHORT_NAMES.get(var, var)}@{lv}"))
    return jobs


# --------------------------------------------------------------------------- #
# ERA5 — reanalysis (reanalysis-era5-{single,pressure}-levels-monthly-means)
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
    """ERA5 monthly-means request body for ONE variable (all years)."""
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
    """Lists the ERA5 jobs. `include_reference` adds SST/precip (reference only)."""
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
    for var in sl:                              # single-level: one file per variable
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
# I/O (lazy import of cdsapi / xarray)
# --------------------------------------------------------------------------- #
def validate_netcdf(path: Path) -> tuple[bool, str]:
    """Checks that a downloaded NetCDF opens and decodes dims/variables."""
    try:
        import xarray as xr
    except ImportError:
        return False, "xarray not available for validation"
    try:
        with xr.open_dataset(path) as dsx:
            data_vars = list(dsx.data_vars)
            dims = dict(dsx.sizes)
            if not data_vars:
                return False, f"no data variables (dims={dims})"
            if any(n == 0 for n in dims.values()):
                return False, f"empty dimension: {dims}"
            return True, f"vars={data_vars} dims={dims}"
    except Exception as exc:  # noqa: BLE001 — we want the exact reason
        return False, f"does not decode: {type(exc).__name__}: {exc}"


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
    """Downloads a list of jobs. Returns (downloaded, failed).

    `validate_first`: after fetching the FIRST file successfully, validates that it opens
    before continuing (netcdf "Experimental" format gate); on failure, ABORTS the whole
    batch (systemic format/config problem).
    `continue_on_error`: LATER failures (e.g. a system lacking a certain variable
    -> MarsNoDataError) are recorded and the run continues; they are summarized at the end.
    """
    pending = [j for j in jobs if not (skip_existing and j.out_path.exists())]
    skipped = len(jobs) - len(pending)
    if limit is not None:
        pending = pending[:limit]
    log(f"Jobs: {len(jobs)} total · {skipped} already present · {len(pending)} to download"
        + (f" (limit={limit})" if limit else ""))

    if dry_run:
        for j in pending:
            log(f"  [dry] {j.label} -> {j.out_path}" + (f"  ({j.note})" if j.note else ""))
        return [], []

    import cdsapi  # lazy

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
            tmp.replace(j.out_path)  # atomic rename: the file only remains if completed
        except Exception as exc:  # noqa: BLE001
            tmp.unlink(missing_ok=True)
            msg = str(exc).splitlines()[0]
            failed.append((j, msg))
            log(f"  ✗ FAILED: {msg}")
            if not continue_on_error:
                raise
            continue
        done.append(j)

        if validate_first and not validated:        # format gate at the 1st success
            ok, msg = validate_netcdf(j.out_path)
            if not ok:
                raise RuntimeError(
                    f"Validation gate FAILED on the first file ({j.out_path}): {msg}. "
                    f"Aborting before the bulk download. Check data_format (netcdf vs grib?)."
                )
            log(f"  ✓ validation OK: {msg}")
            validated = True

    log(f"Summary: {len(done)} downloaded · {skipped} already present · {len(failed)} failed")
    for j, msg in failed:
        log(f"  ✗ {j.label}: {msg}")
    return done, failed
