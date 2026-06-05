#!/usr/bin/env python3
"""Prepara el almacenamiento de datos: crea los árboles externos y los symlinks.

Lee `paths.local.yaml` (si existe) con las rutas físicas de la máquina y crea:

    data/raw       -> <raw>        (+ subcarpetas por fuente)
    data/interim   -> <interim>
    data/processed -> <processed>

Para un campo ausente/vacío, deja el directorio DENTRO del repo (sin symlink).
Idempotente y no destructivo: si `data/<x>` ya es un directorio REAL con
contenido, avisa y no lo toca (evita borrar datos por accidente).

Uso:
    python scripts/setup_storage.py            # aplica
    python scripts/setup_storage.py --dry-run  # solo muestra qué haría
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

try:
    import yaml
except ImportError:
    sys.exit("Falta PyYAML (pip install pyyaml / conda install pyyaml).")

REPO = Path(__file__).resolve().parents[1]
LOGICAL = ("raw", "interim", "processed")

# Subcarpetas por fuente bajo `raw` (las de CDS van primero; el resto, listas).
RAW_SUBFOLDERS = [
    "c3s",                    # hindcasts estacionales C3S (cdsapi)
    "era5/single_level",      # reanálisis ERA5 single-level (cdsapi)
    "era5/pressure_level",    # reanálisis ERA5 pressure-level (cdsapi)
    "oisst",                  # NOAA OISST (no-CDS)
    "gpcc",                   # GPCC (no-CDS)
    "norcpm1",                # NorCPM1 (no-CDS)
]


def load_local_paths() -> dict:
    f = REPO / "paths.local.yaml"
    if not f.exists():
        print("· No hay paths.local.yaml -> los datos quedarán dentro del repo.")
        print("  (copia paths.local.yaml.example y edítalo para usar discos externos)")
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
    """Crea/actualiza el symlink data/<name> -> root."""
    root = Path(root_str)
    link_path = REPO / "data" / name

    if not root.is_absolute():
        print(f"  ! '{name}': la ruta no es absoluta ({root_str}); se omite.")
        return

    ensure_external_tree(name, root, dry)

    # Estado actual del punto de enlace.
    if link_path.is_symlink():
        current = Path(link_path.readlink())
        if current == root:
            print(f"  ok     data/{name} -> {root} (ya correcto)")
            return
        print(f"  relink data/{name}: {current} -> {root}")
        if not dry:
            link_path.unlink()
            link_path.symlink_to(root, target_is_directory=True)
        return

    if link_path.exists():  # directorio o fichero real
        contents = [p for p in link_path.iterdir()] if link_path.is_dir() else [link_path]
        non_keep = [p for p in contents if p.name != ".gitkeep"]
        if non_keep:
            print(f"  ! data/{name} es un directorio REAL con contenido; "
                  f"NO lo toco. Muévelo a {root} a mano y reejecuta.")
            return
        print(f"  swap   data/{name} (dir vacío) -> symlink a {root}")
        if not dry:
            for p in contents:       # quita el .gitkeep si lo hubiera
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
        print(f"  ! data/{name} es symlink pero no hay ruta local; lo dejo como está.")
        return
    if not d.exists():
        print(f"  mkdir  data/{name} (en el repo)")
        if not dry:
            d.mkdir(parents=True, exist_ok=True)
    if name == "raw":
        ensure_external_tree("raw", d, dry)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dry-run", action="store_true", help="solo muestra acciones")
    args = ap.parse_args()

    paths = load_local_paths()
    (REPO / "data").mkdir(exist_ok=True)

    print(f"Repo: {REPO}")
    print(f"{'(dry-run) ' if args.dry_run else ''}Configurando almacenamiento...")
    for name in LOGICAL:
        if name in paths:
            link(name, paths[name], args.dry_run)
        else:
            keep_in_repo(name, args.dry_run)

    print("Listo." if not args.dry_run else "Listo (dry-run, sin cambios).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
