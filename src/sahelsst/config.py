"""Configuration loading and path resolution.

A single source of truth (`config/config.yaml`) plus the local physical paths
(symlinks created by `scripts/setup_storage.py`). The rest of the package imports
`load_config()` and `resolve_path()` from here; nobody hardcodes paths.
"""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path

import yaml


def repo_root() -> Path:
    """Repo root (two levels above this file)."""
    return Path(__file__).resolve().parents[2]


@lru_cache(maxsize=None)
def load_config(path: str | Path | None = None) -> dict:
    """Loads `config/config.yaml` (or the given path) as a dict."""
    p = Path(path) if path is not None else repo_root() / "config" / "config.yaml"
    with open(p, "r", encoding="utf-8") as fh:
        return yaml.safe_load(fh)


def resolve_path(p: str | Path) -> Path:
    """Converts a logical config path to absolute (relative to the root)."""
    p = Path(p)
    return p if p.is_absolute() else (repo_root() / p)


@lru_cache(maxsize=None)
def _local_paths() -> dict:
    """Reads `paths.local.yaml` (gitignored) if present — physical paths of this machine."""
    p = repo_root() / "paths.local.yaml"
    if p.exists():
        with open(p, "r", encoding="utf-8") as fh:
            return yaml.safe_load(fh) or {}
    return {}


def local_path(key: str) -> Path | None:
    """Local physical path by key (e.g. 'norcpm1_raw'), from paths.local.yaml. None if missing."""
    v = _local_paths().get(key)
    return resolve_path(v) if v else None


def data_dir(kind: str, cfg: dict | None = None) -> Path:
    """Resolved data directory: kind in {raw, interim, processed, figures}."""
    cfg = cfg or load_config()
    return resolve_path(cfg["paths"][kind])


def study_years(cfg: dict | None = None) -> list[int]:
    """Years of the study period (inclusive), e.g. 1993..2016."""
    cfg = cfg or load_config()
    p = cfg["period"]
    return list(range(int(p["year_start"]), int(p["year_end"]) + 1))
