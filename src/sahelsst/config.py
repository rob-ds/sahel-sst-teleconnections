"""Carga de configuración y resolución de rutas.

Una sola fuente de verdad (`config/config.yaml`) más las rutas físicas locales
(symlinks creados por `scripts/setup_storage.py`). El resto del paquete importa
`load_config()` y `resolve_path()` desde aquí; nadie hardcodea rutas.
"""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path

import yaml


def repo_root() -> Path:
    """Raíz del repo (dos niveles por encima de este fichero)."""
    return Path(__file__).resolve().parents[2]


@lru_cache(maxsize=None)
def load_config(path: str | Path | None = None) -> dict:
    """Carga `config/config.yaml` (o la ruta dada) como dict."""
    p = Path(path) if path is not None else repo_root() / "config" / "config.yaml"
    with open(p, "r", encoding="utf-8") as fh:
        return yaml.safe_load(fh)


def resolve_path(p: str | Path) -> Path:
    """Convierte una ruta lógica del config en absoluta (relativa a la raíz)."""
    p = Path(p)
    return p if p.is_absolute() else (repo_root() / p)


@lru_cache(maxsize=None)
def _local_paths() -> dict:
    """Lee `paths.local.yaml` (gitignored) si existe — rutas físicas de esta máquina."""
    p = repo_root() / "paths.local.yaml"
    if p.exists():
        with open(p, "r", encoding="utf-8") as fh:
            return yaml.safe_load(fh) or {}
    return {}


def local_path(key: str) -> Path | None:
    """Ruta física local por clave (p.ej. 'norcpm1_raw'), de paths.local.yaml. None si falta."""
    v = _local_paths().get(key)
    return resolve_path(v) if v else None


def data_dir(kind: str, cfg: dict | None = None) -> Path:
    """Directorio de datos resuelto: kind in {raw, interim, processed, figures}."""
    cfg = cfg or load_config()
    return resolve_path(cfg["paths"][kind])


def study_years(cfg: dict | None = None) -> list[int]:
    """Años del periodo de estudio (inclusive), p.ej. 1993..2016."""
    cfg = cfg or load_config()
    p = cfg["period"]
    return list(range(int(p["year_start"]), int(p["year_end"]) + 1))
