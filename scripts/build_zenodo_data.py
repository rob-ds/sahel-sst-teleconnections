#!/usr/bin/env python
"""Build the derived-data package for Zenodo in release/zenodo_data/.

Copies the CSVs of `data/interim` (not `_stale_2026-06/`) to `release/zenodo_data/data/`, keeping
their relative paths. NorCPM1 was provided by its team and is not redistributable until they
confirm otherwise, so every row that names it in any column is dropped, and `EXCLUDED` files stay
out because each of their rows describes it. `ORPHANED` files (no tracked script writes them)
stay out too. Kept rows are written back field by field, with the
numbers untouched. The script then checks that no name of the system is left and writes
MANIFEST.csv and SHA256SUMS.

`data/` is git-ignored; MANIFEST.csv, SHA256SUMS, README_data.md and zenodo_metadata.json are
tracked.

Usage:
    python scripts/build_zenodo_data.py
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import re
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from sahelsst import config as C

EXCLUDED = {"metrics/norcpm1_vs_c3s.csv", "metrics/norcpm1_vs_c3s_summary.csv"}
# No tracked script writes these (the moisture toggle was deleted in 884c958) and the paper does not
# use them, so they stay out of the package even if a copy is left in data/interim.
ORPHANED = {"metrics/toggle_moisture.csv", "metrics/toggle_moisture_detrend.csv"}
NAMES = re.compile(r"norcpm|noresm", re.IGNORECASE)
HEADER_OK = {"metrics/partial_r_without_norcpm1.csv"}     # C3S-only sample, named in its file name


def _copy_filtered(src: Path, dest: Path) -> tuple[int, int]:
    """Write `src` without the rows that name the system; (rows kept, rows removed)."""
    with open(src, newline="") as fh:
        reader = csv.reader(fh)
        header = next(reader)
        rows = list(reader)
    kept = [r for r in rows if not any(NAMES.search(field) for field in r)]
    dest.parent.mkdir(parents=True, exist_ok=True)
    with open(dest, "w", newline="") as fh:
        writer = csv.writer(fh, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(kept)
    return len(kept), len(rows) - len(kept)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.parse_args()
    cfg = C.load_config()
    idir = C.data_dir("interim", cfg).resolve()
    out = C.repo_root() / "release" / "zenodo_data"
    ddir = out / "data"
    if ddir.exists():
        shutil.rmtree(ddir)

    manifest = []
    for src in sorted(idir.rglob("*.csv")):
        rel = src.relative_to(idir).as_posix()
        if rel.startswith("_stale") or rel in EXCLUDED or rel in ORPHANED:
            continue
        dest = ddir / rel
        kept, removed = _copy_filtered(src, dest)
        text = dest.read_text()
        if rel not in HEADER_OK and NAMES.search(text):
            raise SystemExit(f"{rel}: NorCPM1 still named after filtering")
        manifest.append(dict(file=f"data/{rel}", rows=kept, rows_removed=removed,
                             bytes=dest.stat().st_size))

    with open(out / "MANIFEST.csv", "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(manifest[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(manifest)

    listed = [ddir.parent / m["file"] for m in manifest] + [out / "MANIFEST.csv"]
    with open(out / "SHA256SUMS", "w") as fh:
        for path in listed:
            fh.write(f"{_sha256(path)}  {path.relative_to(out).as_posix()}\n")

    n_removed = sum(m["rows_removed"] for m in manifest)
    print(f"OK -> {out}  ({len(manifest)} files, {n_removed} NorCPM1 rows removed)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
