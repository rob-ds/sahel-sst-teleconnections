#!/usr/bin/env python3
"""Descarga de datos crudos desde el CDS: hindcasts C3S + reanálisis ERA5.

Las fuentes no-CDS (OISST, GPCC, NorCPM1) se tratan en un script aparte.

Ejemplos:
    # Ver qué se bajaría (sin red):
    python scripts/01_download.py --dry-run

    # Gate de formato: baja y valida UN solo fichero, y para:
    python scripts/01_download.py --validate-only

    # Descarga completa (salta los ya presentes; valida el primero):
    python scripts/01_download.py --source all

    # Solo ERA5, incluyendo SST/precip de referencia:
    python scripts/01_download.py --source era5 --include-reference

Requiere `~/.cdsapirc` con la API key del CDS (https://cds.climate.copernicus.eu/how-to-api).
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from sahelsst.config import load_config  # noqa: E402
from sahelsst.data.cds import c3s_jobs, era5_jobs, download_jobs  # noqa: E402


def _centre_of(job) -> str | None:
    """Centro originario de un job C3S (None para ERA5).

    Los ficheros C3S se nombran `{centre}_s{system}_...`; ERA5 `era5_...`.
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

    # Filtros operativos por centro (NO tocan la ciencia: el pool del config
    # queda intacto; solo se decide qué se baja en esta corrida).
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
    ap.add_argument("--dry-run", action="store_true", help="lista jobs, no descarga")
    ap.add_argument("--validate-only", action="store_true",
                    help="baja y valida UN fichero (el primero pendiente) y para")
    ap.add_argument("--include-reference", action="store_true",
                    help="ERA5: incluir SST/precip (solo referencia)")
    ap.add_argument("--limit", type=int, default=None, help="máximo de jobs a descargar")
    ap.add_argument("--no-skip", action="store_true",
                    help="no saltar ficheros ya presentes (re-descarga)")
    ap.add_argument("--exclude-centre", action="append", metavar="CENTRE",
                    help="omitir un centro C3S en esta corrida (repetible); p.ej. --exclude-centre cmcc")
    ap.add_argument("--only-centre", action="append", metavar="CENTRE",
                    help="bajar SOLO estos centros C3S (repetible)")
    args = ap.parse_args()

    jobs = build_jobs(args.source, args.include_reference,
                      exclude_centre=args.exclude_centre, only_centre=args.only_centre)
    print(f"Fuente: {args.source} · {len(jobs)} jobs enumerados")

    if args.validate_only:
        download_jobs(jobs, skip_existing=not args.no_skip, validate_first=True,
                      continue_on_error=False, limit=1)
        print("Gate de validación superado. Relanza sin --validate-only para la descarga completa.")
        return 0

    _, failed = download_jobs(jobs, skip_existing=not args.no_skip, validate_first=True,
                              limit=args.limit, dry_run=args.dry_run)
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
