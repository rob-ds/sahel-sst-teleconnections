#!/usr/bin/env python3
"""Download of raw data from the CDS: C3S hindcasts + ERA5 reanalysis.

Non-CDS sources (OISST, GPCC, NorCPM1) are handled in a separate script.

Examples:
    # See what would be downloaded (no network):
    python scripts/01_download.py --dry-run

    # Format gate: downloads and validates ONE single file, then stops:
    python scripts/01_download.py --validate-only

    # Full download (skips those already present; validates the first):
    python scripts/01_download.py --source all

    # ERA5 only, including reference SST/precip:
    python scripts/01_download.py --source era5 --include-reference

Requires `~/.cdsapirc` with the CDS API key (https://cds.climate.copernicus.eu/how-to-api).
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from sahelsst.config import load_config  # noqa: E402
from sahelsst.data.cds import c3s_jobs, era5_jobs, download_jobs  # noqa: E402


def _centre_of(job) -> str | None:
    """Originating centre of a C3S job (None for ERA5).

    C3S files are named `{centre}_s{system}_...`; ERA5 `era5_...`.
    """
    if job.source != "c3s":
        return None
    return job.out_path.name.split("_", 1)[0]


def build_jobs(source: str, include_reference: bool,
               exclude_centre=None, only_centre=None):
    cfg = load_config()
    jobs = []
    if source in ("c3s", "all"):
        jobs += c3s_jobs(cfg)
    if source in ("era5", "all"):
        jobs += era5_jobs(cfg, include_reference=include_reference)

    # Operational filters by centre (they do NOT touch the science: the config pool
    # stays intact; this only decides what is downloaded in this run).
    if only_centre:
        only = {c.lower() for c in only_centre}
        jobs = [j for j in jobs if _centre_of(j) in only]
    if exclude_centre:
        excl = {c.lower() for c in exclude_centre}
        jobs = [j for j in jobs if _centre_of(j) not in excl]
    return jobs


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", choices=["c3s", "era5", "all"], default="all")
    ap.add_argument("--dry-run", action="store_true", help="list jobs, do not download")
    ap.add_argument("--validate-only", action="store_true",
                    help="download and validate ONE file (the first pending) and stop")
    ap.add_argument("--include-reference", action="store_true",
                    help="ERA5: include SST/precip (reference only)")
    ap.add_argument("--limit", type=int, default=None, help="maximum number of jobs to download")
    ap.add_argument("--no-skip", action="store_true",
                    help="do not skip files already present (re-download)")
    ap.add_argument("--exclude-centre", action="append", metavar="CENTRE",
                    help="omit a C3S centre in this run (repeatable); e.g. --exclude-centre cmcc")
    ap.add_argument("--only-centre", action="append", metavar="CENTRE",
                    help="download ONLY these C3S centres (repeatable)")
    args = ap.parse_args()

    jobs = build_jobs(args.source, args.include_reference,
                      exclude_centre=args.exclude_centre, only_centre=args.only_centre)
    print(f"Source: {args.source} · {len(jobs)} jobs enumerated")

    if args.validate_only:
        download_jobs(jobs, skip_existing=not args.no_skip, validate_first=True,
                      continue_on_error=False, limit=1)
        print("Validation gate passed. Rerun without --validate-only for the full download.")
        return 0

    _, failed = download_jobs(jobs, skip_existing=not args.no_skip, validate_first=True,
                              limit=args.limit, dry_run=args.dry_run)
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
