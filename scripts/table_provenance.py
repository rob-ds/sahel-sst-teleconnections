#!/usr/bin/env python
"""Table S2 (supplement) — data provenance, from `docs/data_provenance.json` plus curation.

The observations that the reproducible download manifest covers (GPCC, OISST, and HadISST1 if
it is ever added to the manifest) take their version / DOI / access date from it (source of
truth; sha256 lives in the repo). The reanalysis (ERA5) and the reforecasts (the C3S systems and
NorCPM1) are curated here, since they come from the CDS or the NorCPM team and not from that
manifest. Anything the manifest does not carry is left EMPTY and warned about on stdout — never
invented.

Writes Markdown to `docs/tables/table_S2_data_provenance.md`.

Usage:
    python scripts/table_provenance.py
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from sahelsst import config as C

COLS = ["Dataset", "Variable / use", "Version", "Native resolution", "Record",
        "Period used", "Source · DOI / URL", "Accessed"]

MISSING = ""            # a cell the manifest cannot fill; never guessed

# HadISST is read from paths.local.yaml and was never downloaded by 02_download_obs.py, so the
# manifest carries no entry for it. It cannot be added there by hand either: 02_download_obs.py
# rewrites docs/data_provenance.json wholesale from the raw manifest on every download. Hence a
# hardcoded version, used ONLY when the manifest carries none (a future manifest entry wins).
HADISST_VERSION = "HadISST 1.1"


DECADE_RE = re.compile(r"_(\d{4})_(\d{4})_\d+\.nc$")     # ..._1921_1930_10.nc; NOT the v2022 tag


def _span(entries) -> str:
    """Year span covered by a set of manifest entries, read off their decade file names."""
    years = [int(y) for v in entries
             for m in [DECADE_RE.search(v.get("usable_file", ""))] if m for y in m.groups()]
    return f"{min(years)}–{max(years)}" if years else MISSING


def _accessed(entries) -> str:
    """Access date, or the range when a dataset was downloaded in more than one go."""
    dates = sorted({v["access_date"] for v in entries if v.get("access_date")})
    if not dates:
        return MISSING
    return dates[0] if len(dates) == 1 else f"{dates[0]} – {dates[-1]}"


def main() -> int:
    argparse.ArgumentParser(description=__doc__,
                            formatter_class=argparse.RawDescriptionHelpFormatter).parse_args()
    prov = json.loads((C.repo_root() / "docs" / "data_provenance.json").read_text())
    by: dict[str, list] = {}
    for v in prov.values():
        by.setdefault(v.get("source", "?"), []).append(v)

    gpcc = by.get("gpcc", [])
    oisst = by.get("oisst", [])
    had = by.get("hadisst", [])          # not in the manifest today: HadISST is read from
                                         # paths.local.yaml, outside data/raw

    missing = []
    if not gpcc:
        missing.append("GPCC (version, DOI, access date)")
    if not oisst:
        missing.append("OISST (version, access date)")
    if not had:
        missing.append(f"HadISST1 (DOI, access date; version falls back to {HADISST_VERSION})")

    g = gpcc[0] if gpcc else {}
    o = oisst[0] if oisst else {}
    h = had[0] if had else {}

    gpcc_doi = (f"DWD · DOI [{g['doi']}](https://doi.org/{g['doi']})" if g.get("doi")
                else "DWD")
    had_doi = (f"Met Office Hadley Centre · Rayner et al. (2003), "
               f"DOI [{h['doi']}](https://doi.org/{h['doi']})" if h.get("doi")
               else "Met Office Hadley Centre · Rayner et al. (2003)")

    rows = [
        ["GPCC Full Data Monthly",
         "Rainfall → Sahel footprint (Z response coefficient)",
         g.get("version", MISSING).replace("GPCC Full Data Monthly ", ""), "1.0°",
         _span(gpcc),
         "1993–2016 (main analysis); 1921–2016 (non-stationarity analysis)",
         gpcc_doi, _accessed(gpcc)],
        ["NOAA OISST",
         "SST → predictor (basin indices, homogeneous maps)",
         o.get("version", MISSING).replace("NOAA OISST ", "").replace(" (PSL)", ""), "0.25°",
         "1981–present",
         "1993–2016 (main analysis)",
         "NOAA PSL · psl.noaa.gov (THREDDS)", _accessed(oisst)],
        ["HadISST1",
         "SST → observed mode of each sliding window (non-stationarity analysis)",
         h.get("version") or HADISST_VERSION, "1.0°",
         "1870–present",
         "1921–2016 (non-stationarity analysis)",
         had_doi, _accessed(had)],
        # Matches the ERA5 row of the manuscript's Table S2: only the pressure-level variables,
        # hence only the pressure-level DOI. The derived-data README also cites the
        # single-level product (doi:10.24381/cds.f17050d7); Table S2 does not.
        ["ERA5 reanalysis",
         "u, v and q at 850 hPa; χ₂₀₀ → mechanism diagnostics",
         "ERA5", "~0.25° (regridded to 1°)", "1940–present", "1993–2016",
         "Copernicus C3S/CDS · Hersbach et al. (2020), "
         "DOI [10.24381/cds.6860a573](https://doi.org/10.24381/cds.6860a573)", MISSING],
        ["C3S seasonal multi-system",
         "SST / rainfall / wind reforecasts of the 15 C3S systems of Table 1",
         "C3S seasonal (CDS)", "native → regridded to 1°", "system-dependent",
         "common reforecast window 1993–2016",
         "Copernicus CDS · per-system documentation pages of the C3S catalogue", MISSING],
        ["NorCPM1",
         "SST / rainfall / wind reforecasts of NorCPM1 (Table 1)",
         "NorCPM1 (i2)", "native → regridded to 1°", "1993–2020",
         "common reforecast window 1993–2016",
         "BCCR · provided by the NorCPM team, Bethke et al. (2021)", MISSING],
    ]

    hdr = ("**Table S2.** Data sets used in the analysis: observations, reanalysis and the "
           "seasonal reforecasts, with variable and use, version, native resolution, record, "
           "period used, source and access date, and a DOI where the provider issues one. "
           "The datasets covered by the reproducible download manifest "
           "`data_provenance.json` carry their version / DOI / access date from it "
           "(sha256 in the repo); the reanalysis and the C3S reforecasts come from the Copernicus "
           "Climate Data Store, and the NorCPM1 reforecasts were provided by the NorCPM team. "
           "The C3S reforecast entry follows the per-system documentation pages of the C3S "
           "catalogue, accessed 28 September 2026, as the Period column of Table 1 does; the "
           "overview page of the same catalogue documents different reforecast periods for "
           "NCEP CFSv2, BoM ACCESS-S2 and JMA CPS4 and CPS3. The main analysis is cropped to "
           "the common JAS window 1993–2016 and regridded to a 1° grid; the non-stationarity analysis (Section 4.4) "
           "is the only part that reaches back to 1921, with HadISST1 and the full GPCC record. "
           "An empty cell means the manifest does not carry that field.")
    out = [hdr, "", "| " + " | ".join(COLS) + " |", "|" + "|".join(["---"] * len(COLS)) + "|"]
    out += ["| " + " | ".join(r) + " |" for r in rows]
    doc = "\n".join(out) + "\n"

    dest = C.repo_root() / "docs" / "tables" / "table_S2_data_provenance.md"
    dest.write_text(doc)
    print(doc)
    for m in missing:
        print(f"WARNING: data_provenance.json carries no entry for {m} -> cells left empty")
    print(f"OK -> {dest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
