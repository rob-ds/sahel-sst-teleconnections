#!/usr/bin/env python3
"""Prepare data storage: create the external trees and the symlinks.

Reads `paths.local.yaml` (if present) with the machine's physical paths and creates:

    data/raw       -> <raw>        (+ subfolders per source)
    data/interim   -> <interim>
    data/processed -> <processed>

For an absent/empty field, leaves the directory INSIDE the repo (no symlink).
Idempotent and non-destructive: if `data/<x>` is already a REAL directory with
content, warns and leaves it alone (avoids deleting data by accident).

Usage:
    python scripts/setup_storage.py            # apply
    python scripts/setup_storage.py --dry-run  # only show what it would do
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

try:
    import yaml
except ImportError:
    sys.exit("PyYAML missing (pip install pyyaml / conda install pyyaml).")

REPO = Path(__file__).resolve().parents[1]
LOGICAL = ("raw", "interim", "processed")

# Subfolders per source under `raw` (CDS ones go first; the rest, ready).
RAW_SUBFOLDERS = [
    "c3s",                    # C3S seasonal hindcasts (cdsapi)
    "era5/single_level",      # ERA5 single-level reanalysis (cdsapi)
    "era5/pressure_level",    # ERA5 pressure-level reanalysis (cdsapi)
    "oisst",                  # NOAA OISST (non-CDS)
    "gpcc",                   # GPCC (non-CDS)
    "norcpm1",                # NorCPM1 (non-CDS)
]


def load_local_paths() -> dict:
    f = REPO / "paths.local.yaml"
    if not f.exists():
        print("· No paths.local.yaml -> the data will stay inside the repo.")
        print("  (copy paths.local.yaml.example and edit it to use external disks)")
        return {}
    data = yaml.safe_load(f.read_text()) or {}
    return {k: str(v).strip() for k, v in data.items() if v and str(v).strip()}


def ensure_external_tree(name: str, root: Path, dry: bool) -> None:
    subs = RAW_SUBFOLDERS if name == "raw" else []
    targets = [root] + [root / s for s in subs]
    for t in targets:
        if t.exists():
            continue
        print(f"  mkdir  {t}")
        if not dry:
            t.mkdir(parents=True, exist_ok=True)


def link(name: str, root_str: str, dry: bool) -> None:
    """Create/update the symlink data/<name> -> root."""
    root = Path(root_str)
    link_path = REPO / "data" / name

    if not root.is_absolute():
        print(f"  ! '{name}': the path is not absolute ({root_str}); skipped.")
        return

    ensure_external_tree(name, root, dry)

    # Current state of the link point.
    if link_path.is_symlink():
        current = Path(link_path.readlink())
        if current == root:
            print(f"  ok     data/{name} -> {root} (already correct)")
            return
        print(f"  relink data/{name}: {current} -> {root}")
        if not dry:
            link_path.unlink()
            link_path.symlink_to(root, target_is_directory=True)
        return

    if link_path.exists():  # real directory or file
        contents = [p for p in link_path.iterdir()] if link_path.is_dir() else [link_path]
        non_keep = [p for p in contents if p.name != ".gitkeep"]
        if non_keep:
            print(f"  ! data/{name} is a REAL directory with content; "
                  f"NOT touching it. Move it to {root} by hand and rerun.")
            return
        print(f"  swap   data/{name} (empty dir) -> symlink to {root}")
        if not dry:
            for p in contents:       # remove the .gitkeep if any
                p.unlink()
            link_path.rmdir()
            link_path.symlink_to(root, target_is_directory=True)
        return

    print(f"  link   data/{name} -> {root}")
    if not dry:
        link_path.parent.mkdir(parents=True, exist_ok=True)
        link_path.symlink_to(root, target_is_directory=True)


def keep_in_repo(name: str, dry: bool) -> None:
    d = REPO / "data" / name
    if d.is_symlink():
        print(f"  ! data/{name} is a symlink but there is no local path; leaving it as is.")
        return
    if not d.exists():
        print(f"  mkdir  data/{name} (in the repo)")
        if not dry:
            d.mkdir(parents=True, exist_ok=True)
    if name == "raw":
        ensure_external_tree("raw", d, dry)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dry-run", action="store_true", help="only show actions")
    args = ap.parse_args()

    paths = load_local_paths()
    (REPO / "data").mkdir(exist_ok=True)

    print(f"Repo: {REPO}")
    print(f"{'(dry-run) ' if args.dry_run else ''}Configuring storage...")
    for name in LOGICAL:
        if name in paths:
            link(name, paths[name], args.dry_run)
        else:
            keep_in_repo(name, args.dry_run)

    print("Done." if not args.dry_run else "Done (dry-run, no changes).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
