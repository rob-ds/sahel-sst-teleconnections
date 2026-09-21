#!/usr/bin/env python
"""Table S3 (suplementario) — procedencia de datos, desde `docs/data_provenance.json` + curado.

Las observaciones (GPCC, OISST) salen del manifiesto de descarga reproducible (versión, DOI, fecha
de acceso = fuente de verdad; sha256 en el repo); el reanálisis (ERA5) y los forecasts (C3S
multi-sistema) se añaden curados. Emite Markdown a `docs/tables/table_S3_data_provenance.md`.

Uso:
    python scripts/34_table_S3_provenance.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from sahelsst import config as C

COLS = ["Conjunto", "Variable / uso", "Versión", "Resolución nativa", "Periodo usado",
        "Fuente · DOI / URL", "Acceso"]


def main() -> int:
    prov = json.loads((C.repo_root() / "docs" / "data_provenance.json").read_text())
    by: dict[str, list] = {}
    for v in prov.values():
        by.setdefault(v.get("source", "?"), []).append(v)
    # GPCC: the manifest also lists the 1921-1980 decades, downloaded for the sliding-window
    # side experiment. This table describes the MANUSCRIPT pipeline, so pick the decade the
    # manuscript period sits in; picking [0] would make the access date drift with the manifest.
    g = next(v for v in by["gpcc"] if "1981_1990" in v["url"])
    o = by["oisst"][0]

    rows = [
        ["GPCC Full Data Monthly",
         "Precipitación → footprint del Sahel (coef. de respuesta Z)",
         g["version"].replace("GPCC Full Data Monthly ", ""), "1.0°",
         "1981–2020 (usado 1993–2016)",
         f"DWD · DOI [{g['doi']}](https://doi.org/{g['doi']})", g["access_date"]],
        ["NOAA OISST",
         "SST → predictor (índices de cuenca, mapas homogéneos)",
         o["version"].replace("NOAA OISST ", "").replace(" (PSL)", ""), "0.25°",
         "1981– (usado 1993–2016)",
         "NOAA PSL · psl.noaa.gov (THREDDS)", o["access_date"]],
        ["ERA5 reanalysis",
         "u, v y q en 850 hPa; χ₂₀₀ → diagnóstico de mecanismo",
         "ERA5", "~0.25° (regrid 1°)", "1993–2016",
         "Copernicus C3S/CDS · Hersbach et al. (2020), "
         "DOI [10.24381/cds.6860a573](https://doi.org/10.24381/cds.6860a573)", "—"],
        ["C3S seasonal multi-system",
         "Reforecasts SST/precip/viento de los 16 sistemas (Tablas 1, S2)",
         "C3S seasonal (CDS)", "nativo → regrid 1°", "reforecast común 1993–2016",
         "Copernicus CDS · *Description of the C3S seasonal multi-system*", "—"],
    ]

    hdr = ("**Tabla S3.** Procedencia de los datos. Observaciones (GPCC, OISST) con versión / DOI / "
           "fecha de acceso desde el manifiesto reproducible `data_provenance.json` (sha256 en el "
           "repo); reanálisis y forecasts del Climate Data Store de Copernicus. Todo recortado a la "
           "ventana común JAS 1993–2016 y regrid a malla de 1°.")
    out = [hdr, "", "| " + " | ".join(COLS) + " |", "|" + "|".join(["---"] * len(COLS)) + "|"]
    out += ["| " + " | ".join(r) + " |" for r in rows]
    doc = "\n".join(out) + "\n"

    dest = C.repo_root() / "docs" / "tables" / "table_S3_data_provenance.md"
    dest.write_text(doc)
    print(doc)
    print(f"OK -> {dest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
