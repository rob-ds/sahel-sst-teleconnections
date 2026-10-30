#!/usr/bin/env python3
"""Download of NON-CDS reference observations: SST (OISST) and precip (GPCC).

Plain HTTP download (no cdsapi). For each source in `observations.download` in the
config: downloads the files, decompresses the `.gz`, validates that the NetCDF opens, and
writes a MANIFEST (`data/raw/obs_manifest.json`) with URL + version + DOI + sha256 + bytes +
access date, so that someone cloning the repo can reproduce and verify exactly what was
downloaded.

NorCPM1 is NOT downloaded here (local data; see `paths.local.yaml: norcpm1_raw`). The
C3S + ERA5 hindcasts go through `scripts/01_download.py` (CDS).

Examples:
    python scripts/02_download_obs.py --dry-run        # list what would be downloaded
    python scripts/02_download_obs.py                  # download all (skips what is present)
    python scripts/02_download_obs.py --source gpcc    # GPCC only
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

# Versioned manifest (machine-agnostic) that travels with the repo (for "Data availability").
TRACKED_PROVENANCE = repo_root() / "docs" / "data_provenance.json"

_UA = "sahelsst-obs-downloader/1.0 (research; netCDF fetch)"


@dataclass
class ObsJob:
    source: str          # "oisst" | "gpcc"
    url: str             # full URL of the file
    out_path: Path       # destination of the DOWNLOADED file (may be .gz)
    gunzip: bool = False  # decompress after download
    version: str = ""
    doi: str = ""
    meta: dict = field(default_factory=dict)

    @property
    def final_path(self) -> Path:
        """File finally usable (.nc); if it was .gz, the decompressed one."""
        if self.gunzip and self.out_path.suffix == ".gz":
            return self.out_path.with_suffix("")  # strip .gz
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
    """Write the local manifest (with local_path) and the VERSIONED copy (without it)."""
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
    """Total size of the resource via a minimal Range request (Content-Range)."""
    req = urllib.request.Request(url, headers={"User-Agent": _UA, "Range": "bytes=0-0"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        cr = r.headers.get("Content-Range", "")
        if "/" in cr:
            return int(cr.split("/")[-1])
        return int(r.headers.get("Content-Length", 0))


def _download(url: str, dest: Path, log=print, timeout: int = 120,
              chunk: int = 16 << 20, max_stall: int = 40) -> None:
    """Download by explicit Range CHUNKS, resumable and tolerant to dropped connections.

    This server (PSL THREDDS) drops each connection after ~10-50 MB, but serves Range
    from any offset. We request the file in chunks; each read writes whatever arrives
    and the loop re-requests from the new offset, so progress is ALWAYS made. The `.part`
    is not deleted (resumable between runs). `max_stall` = no. of consecutive requests
    without progress before aborting.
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
            except Exception as exc:  # noqa: BLE001 — normal drop; we resume
                out.flush()
                if got_this == 0:
                    stall += 1
                    if stall >= max_stall:
                        raise OSError(
                            f"no progress after {max_stall} attempts at {have}/{total}") from exc
                    time.sleep(min(2 * stall, 20))
                    continue
            if got_this == 0:
                stall += 1
                if stall >= max_stall:
                    raise OSError(f"no progress after {max_stall} attempts at {have}/{total}")
                time.sleep(min(2 * stall, 20))
            else:
                stall = 0
    if tmp.stat().st_size < total:
        raise OSError(f"incomplete {tmp.stat().st_size}/{total}")
    tmp.replace(dest)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", choices=["oisst", "gpcc", "all"], default="all")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--no-skip", action="store_true", help="re-download even if it exists")
    args = ap.parse_args()

    cfg = load_config()
    jobs = build_jobs(cfg, args.source)
    print(f"Observations: {args.source} · {len(jobs)} files")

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
            print(f"[{i+1}/{len(jobs)}] {j.source}: {usable.name} already present — skipping")
            continue
        print(f"[{i+1}/{len(jobs)}] {j.source}: {j.url}")
        try:
            _download(j.url, j.out_path)
            sha = _sha256(j.out_path)            # checksum of the downloaded artefact
            nbytes = j.out_path.stat().st_size
            if j.gunzip and j.out_path.suffix == ".gz":
                with gzip.open(j.out_path, "rb") as fin, open(usable, "wb") as fout:
                    shutil.copyfileobj(fin, fout)
                print(f"  decompressed -> {usable.name}")
            ok, msg = validate_netcdf(usable)
            if not ok:
                raise RuntimeError(f"NetCDF validation failed: {msg}")
            print(f"  ✓ {msg}")
            manifest[j.out_path.name] = {
                "source": j.source, "url": j.url, "version": j.version,
                "doi": j.doi, "sha256": sha, "bytes": nbytes,
                "access_date": date.today().isoformat(),
                "local_path": str(j.out_path),
                "usable_file": usable.name,
            }
            _write_manifests(manifest, manifest_path)
        except Exception as exc:  # noqa: BLE001 — the .part is KEPT for resuming
            print(f"  ✗ FAILED: {exc}")
            failed.append((j, str(exc)))

    print(f"\nSummary: {len(jobs)-len(failed)} OK · {len(failed)} failed")
    print(f"Manifest: {manifest_path}")
    for j, msg in failed:
        print(f"  ✗ {j.source} {j.out_path.name}: {msg}")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
