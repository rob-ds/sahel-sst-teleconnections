#!/usr/bin/env python3
"""Descarga de observaciones de referencia NO-CDS: SST (OISST) y precip (GPCC).

Descarga HTTP simple (no cdsapi). Para cada fuente de `observations.download` en el
config: baja los ficheros, descomprime los `.gz`, valida que el NetCDF abre, y escribe
un MANIFIESTO (`data/raw/obs_manifest.json`) con URL + versión + DOI + sha256 + bytes +
fecha de acceso, para que un clonador reproduzca y verifique exactamente lo descargado.

NorCPM1 NO se descarga aquí (datos locales; ver `paths.local.yaml: norcpm1_raw`). Los
hindcasts C3S + ERA5 van por `scripts/01_download.py` (CDS).

Ejemplos:
    python scripts/02_download_obs.py --dry-run        # lista qué bajaría
    python scripts/02_download_obs.py                  # baja todo (salta lo ya presente)
    python scripts/02_download_obs.py --source gpcc    # solo GPCC
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import shutil
import sys
import time
import urllib.request
from dataclasses import dataclass, field
from datetime import date
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from sahelsst.config import data_dir, load_config, repo_root  # noqa: E402
from sahelsst.data.cds import validate_netcdf                  # noqa: E402

# Manifiesto versionado (machine-agnostic) que viaja con el repo (para "Data availability").
TRACKED_PROVENANCE = repo_root() / "docs" / "data_provenance.json"

_UA = "sahelsst-obs-downloader/1.0 (research; netCDF fetch)"


@dataclass
class ObsJob:
    source: str          # "oisst" | "gpcc"
    url: str             # URL completa del fichero
    out_path: Path       # destino del fichero DESCARGADO (puede ser .gz)
    gunzip: bool = False  # descomprimir tras descargar
    version: str = ""
    doi: str = ""
    meta: dict = field(default_factory=dict)

    @property
    def final_path(self) -> Path:
        """Fichero finalmente usable (.nc); si era .gz, el descomprimido."""
        if self.gunzip and self.out_path.suffix == ".gz":
            return self.out_path.with_suffix("")  # quita .gz
        return self.out_path


def build_jobs(cfg: dict, source: str) -> list[ObsJob]:
    raw = data_dir("raw", cfg)
    dl = cfg["observations"]["download"]
    jobs: list[ObsJob] = []
    for name, spec in dl.items():
        if source not in ("all", name):
            continue
        base = spec["base_url"].rstrip("/") + "/"
        out_dir = raw / spec.get("subdir", name)
        for fname in spec["files"]:
            jobs.append(ObsJob(
                source=name,
                url=base + fname,
                out_path=out_dir / fname,
                gunzip=bool(spec.get("gunzip", False)),
                version=spec.get("version", ""),
                doi=spec.get("doi", ""),
            ))
    return jobs


def _write_manifests(manifest: dict, raw_path: Path) -> None:
    """Escribe el manifiesto local (con local_path) y la copia VERSIONADA (sin él)."""
    raw_path.write_text(json.dumps(manifest, indent=2, sort_keys=True))
    stripped = {k: {kk: vv for kk, vv in v.items() if kk != "local_path"}
                for k, v in manifest.items()}
    TRACKED_PROVENANCE.parent.mkdir(parents=True, exist_ok=True)
    TRACKED_PROVENANCE.write_text(json.dumps(stripped, indent=2, sort_keys=True))


def _sha256(path: Path, chunk: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def _content_total(url: str, timeout: int = 60) -> int:
    """Tamaño total del recurso vía una petición Range mínima (Content-Range)."""
    req = urllib.request.Request(url, headers={"User-Agent": _UA, "Range": "bytes=0-0"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        cr = r.headers.get("Content-Range", "")
        if "/" in cr:
            return int(cr.split("/")[-1])
        return int(r.headers.get("Content-Length", 0))


def _download(url: str, dest: Path, log=print, timeout: int = 120,
              chunk: int = 16 << 20, max_stall: int = 40) -> None:
    """Descarga por TROZOS de Range explícitos, resumible y tolerante a cortes.

    Este servidor (PSL THREDDS) corta cada conexión tras ~10-50 MB, pero sirve Range
    desde cualquier offset. Pedimos el fichero en trozos; cada lectura escribe lo que
    llegue y el bucle re-pide desde el nuevo offset, así SIEMPRE se avanza. No se borra
    el `.part` (reanudable entre ejecuciones). `max_stall` = nº de peticiones seguidas
    sin progreso antes de abortar.
    """
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    total = _content_total(url)
    have = tmp.stat().st_size if tmp.exists() else 0
    step = 64 << 20
    nextlog = ((have // step) + 1) * step
    stall = 0
    with open(tmp, "ab") as out:
        while have < total:
            end = min(have + chunk, total) - 1
            headers = {"User-Agent": _UA, "Accept-Encoding": "identity",
                       "Range": f"bytes={have}-{end}"}
            req = urllib.request.Request(url, headers=headers)
            got_this = 0
            try:
                with urllib.request.urlopen(req, timeout=timeout) as resp:
                    while True:
                        buf = resp.read(1 << 20)
                        if not buf:
                            break
                        out.write(buf)
                        have += len(buf)
                        got_this += len(buf)
                        if have >= nextlog:
                            log(f"    {have/1e6:.0f} MB ({100*have/total:.0f}%)")
                            nextlog += step
            except Exception as exc:  # noqa: BLE001 — corte normal; reanudamos
                out.flush()
                if got_this == 0:
                    stall += 1
                    if stall >= max_stall:
                        raise OSError(
                            f"sin progreso tras {max_stall} intentos en {have}/{total}") from exc
                    time.sleep(min(2 * stall, 20))
                    continue
            if got_this == 0:
                stall += 1
                if stall >= max_stall:
                    raise OSError(f"sin progreso tras {max_stall} intentos en {have}/{total}")
                time.sleep(min(2 * stall, 20))
            else:
                stall = 0
    if tmp.stat().st_size < total:
        raise OSError(f"incompleto {tmp.stat().st_size}/{total}")
    tmp.replace(dest)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", choices=["oisst", "gpcc", "all"], default="all")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--no-skip", action="store_true", help="re-descargar aunque exista")
    args = ap.parse_args()

    cfg = load_config()
    jobs = build_jobs(cfg, args.source)
    print(f"Observaciones: {args.source} · {len(jobs)} ficheros")

    if args.dry_run:
        for j in jobs:
            print(f"  [dry] {j.source}: {j.url} -> {j.out_path}"
                  + ("  (+gunzip)" if j.gunzip else ""))
        return 0

    raw = data_dir("raw", cfg)
    manifest_path = raw / "obs_manifest.json"
    manifest = {}
    if manifest_path.exists():
        manifest = json.loads(manifest_path.read_text())

    failed = []
    for i, j in enumerate(jobs):
        usable = j.final_path
        if not args.no_skip and usable.exists():
            print(f"[{i+1}/{len(jobs)}] {j.source}: {usable.name} ya presente — salto")
            continue
        print(f"[{i+1}/{len(jobs)}] {j.source}: {j.url}")
        try:
            _download(j.url, j.out_path)
            sha = _sha256(j.out_path)            # checksum del artefacto descargado
            nbytes = j.out_path.stat().st_size
            if j.gunzip and j.out_path.suffix == ".gz":
                with gzip.open(j.out_path, "rb") as fin, open(usable, "wb") as fout:
                    shutil.copyfileobj(fin, fout)
                print(f"  descomprimido -> {usable.name}")
            ok, msg = validate_netcdf(usable)
            if not ok:
                raise RuntimeError(f"validación NetCDF falló: {msg}")
            print(f"  ✓ {msg}")
            manifest[j.out_path.name] = {
                "source": j.source, "url": j.url, "version": j.version,
                "doi": j.doi, "sha256": sha, "bytes": nbytes,
                "access_date": date.today().isoformat(),
                "local_path": str(j.out_path),
                "usable_file": usable.name,
            }
            _write_manifests(manifest, manifest_path)
        except Exception as exc:  # noqa: BLE001 — se CONSERVA el .part para reanudar
            print(f"  ✗ FALLO: {exc}")
            failed.append((j, str(exc)))

    print(f"\nResumen: {len(jobs)-len(failed)} OK · {len(failed)} fallidos")
    print(f"Manifiesto: {manifest_path}")
    for j, msg in failed:
        print(f"  ✗ {j.source} {j.out_path.name}: {msg}")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
