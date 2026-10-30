"""Display names and order of the forecast systems (Table 1 of the manuscript).

Single source for the FIGURES: any script labelling systems must use `display_name` and
`order_systems` instead of the internal key (`ecmwf_s51`, `dwd_s22`, …), so that labels and row
order match Table 1 throughout the manuscript.

The curated metadata (period, ensemble, atmosphere/ocean, references) live in
`docs/tables/systems_meta.yaml` and are consumed by `scripts/21_table1_systems.py`; that YAML does
not carry the internal system key, so the key→name mapping lives here.

Table 1 order: by centre (ECMWF, UKMO, Météo-France, DWD, CMCC, JMA, ECCC, NCEP, BoM,
NorCPM1) and, within each centre, the operational version first.
"""
from __future__ import annotations

# internal key -> Table 1 name (in Table 1 order)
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

# canonical row/legend order (= insertion order of the dict above)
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
    """Table 1 name of the system; if the key is unknown, returns it unchanged."""
    return DISPLAY_NAMES.get(system, system)


def order_systems(systems) -> list[str]:
    """Sorts `systems` like Table 1. Unknown keys go last, alphabetically."""
    systems = list(systems)
    known = [s for s in TABLE1_ORDER if s in systems]
    unknown = sorted(s for s in systems if s not in DISPLAY_NAMES)
    return known + unknown
