"""Nombres de presentación y orden de los sistemas de predicción (Tabla 1 del manuscrito).

Fuente única para las FIGURAS: cualquier script que rotule sistemas debe usar `display_name`
y `order_systems` en vez de la clave interna (`ecmwf_s51`, `dwd_s22`, …), para que los
rótulos y el orden de filas coincidan con la Tabla 1 en todo el manuscrito.

Los metadatos curados (periodo, ensemble, atmósfera/océano, referencias) viven en
`docs/tables/systems_meta.yaml` y los consume `scripts/21_table1_systems.py`; ese YAML no lleva
la clave interna del sistema, así que el mapeo clave→nombre vive aquí.

Orden de Tabla 1: por centro (ECMWF, UKMO, Météo-France, DWD, CMCC, JMA, ECCC, NCEP, BoM,
NorCPM1) y, dentro de cada centro, la versión operativa primero.
"""
from __future__ import annotations

# clave interna -> nombre de Tabla 1 (en orden de Tabla 1)
DISPLAY_NAMES: dict[str, str] = {
    "ecmwf_s51": "ECMWF SEAS5.1",
    "ecmwf_s5": "ECMWF SEAS5",
    "ukmo_s604": "UKMO GloSea6-GC3.2",
    "meteo_france_s9": "Météo-France System 9",
    "meteo_france_s8": "Météo-France System 8",
    "dwd_s22": "DWD GCFS2.2",
    "dwd_s21": "DWD GCFS2.1",
    "cmcc_s4": "CMCC SPS4",
    "cmcc_s35": "CMCC SPS3.5",
    "jma_s4": "JMA CPS4",
    "jma_s3": "JMA CPS3",
    "eccc_cansipsv3": "ECCC CanSIPSv3",
    "eccc_cansipsv2": "ECCC CanSIPSv2",
    "ncep_s2": "NCEP CFSv2",
    "bom_s2": "BoM ACCESS-S2",
    "norcpm1": "NorCPM1",
}

# orden canónico de filas/leyendas (= orden de inserción del dict de arriba)
TABLE1_ORDER: tuple[str, ...] = tuple(DISPLAY_NAMES)

# Internal key -> producing CENTRE. Two versions of the same centre (ECMWF SEAS5 / SEAS5.1,
# DWD GCFS2.1 / 2.2, ...) share code and therefore share biases, so a resampling that treats
# them as independent units overstates the independent information. This is the single source
# of truth for the centre-level cluster bootstrap (`core.stats.cluster_bootstrap_ci`).
CENTRES: dict[str, str] = {
    "ecmwf_s51": "ECMWF",
    "ecmwf_s5": "ECMWF",
    "ukmo_s604": "UKMO",
    "meteo_france_s9": "Meteo-France",
    "meteo_france_s8": "Meteo-France",
    "dwd_s22": "DWD",
    "dwd_s21": "DWD",
    "cmcc_s4": "CMCC",
    "cmcc_s35": "CMCC",
    "jma_s4": "JMA",
    "jma_s3": "JMA",
    "eccc_cansipsv3": "ECCC",
    "eccc_cansipsv2": "ECCC",
    "ncep_s2": "NCEP",
    "bom_s2": "BoM",
    "norcpm1": "BCCR",
}


def centre(system: str) -> str:
    """Producing centre of a system; unknown keys are returned unchanged (own cluster)."""
    return CENTRES.get(system, system)


def display_name(system: str) -> str:
    """Nombre de Tabla 1 del sistema; si la clave es desconocida, la devuelve tal cual."""
    return DISPLAY_NAMES.get(system, system)


def order_systems(systems) -> list[str]:
    """Ordena `systems` como la Tabla 1. Las claves desconocidas van al final, alfabéticas."""
    systems = list(systems)
    known = [s for s in TABLE1_ORDER if s in systems]
    unknown = sorted(s for s in systems if s not in DISPLAY_NAMES)
    return known + unknown
