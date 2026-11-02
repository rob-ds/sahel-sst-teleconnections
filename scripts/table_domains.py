#!/usr/bin/env python
"""Table S3 (supplement) — the analysis domains, straight from `config/config.yaml`.

One row per USE (predictor, predictand, footprint structure, mechanism, mean-state bias), one
column per basin. Every box is READ from the config, which is the single source
of truth the pipeline itself uses: nothing here is hard-coded, so the table cannot drift from
what the code runs. The only curated part is the prose in the first column and the caption.

The SST display domains (`regression_domains.sst`) are NOT listed: the maps crop them to a fixed
aspect ratio (`MP.crop_aspect`), so the configured boxes are not the plotted extents. The caption
says so instead.

Writes Markdown to `docs/tables/table_S3_domains.md`.

Usage:
    python scripts/table_domains.py
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from sahelsst import config as C

BASINS = ("PAC", "ATL", "MED")
BASIN_NAME = {"PAC": "Tropical Pacific", "ATL": "Tropical Atlantic", "MED": "Mediterranean"}

# Config field names -> the symbols the manuscript uses. Unknown names fall through
# unchanged rather than being silently renamed.
FIELD = {"vpot200": "χ₂₀₀ (velocity potential)",
         "uvq850": "qV₈₅₀ (moisture flux)",
         "mfc850": "−∇·(qV)₈₅₀ (moisture-flux convergence)"}


EXCLUDE_NAME = {"black_sea": "Black Sea", "bay_of_biscay": "Bay of Biscay"}


def _lon(v: float) -> str:
    if v == 0:
        return "0°"
    if v in (180, -180):
        return "180°"
    return f"{abs(v):g}°{'E' if v > 0 else 'W'}"


def _lat(v: float) -> str:
    if v == 0:
        return "0°"
    return f"{abs(v):g}°{'N' if v > 0 else 'S'}"


def fmt_box(box) -> str:
    """[lon_min, lon_max, lat_min, lat_max] -> '170°W–80°W, 10°S–5°N'."""
    lo0, lo1, la0, la1 = box
    lon = "all longitudes" if (lo0, lo1) == (-180, 180) else f"{_lon(lo0)}–{_lon(lo1)}"
    return f"{lon}, {_lat(la0)}–{_lat(la1)}"


def _fields(names) -> str:
    return "; ".join(FIELD.get(n, n) for n in names)


def main() -> int:
    argparse.ArgumentParser(description=__doc__,
                            formatter_class=argparse.RawDescriptionHelpFormatter).parse_args()
    cfg = C.load_config()
    reg = cfg["regions"]
    tm = cfg["teleconnection_metrics"]
    rd = cfg["regression_domains"]
    per = cfg["period"]

    sahel = fmt_box(reg["SAHEL"]["box"])
    waf = fmt_box(rd["precip"]["box"])

    # MED masks two basins that are not open Mediterranean; the note rides with the box.
    med_excl = ", ".join(EXCLUDE_NAME.get(e["name"], e["name"].replace("_", " "))
                         for e in reg["MED"].get("exclude", []))
    mca_sst = {b: fmt_box(reg[b]["box"]) for b in BASINS}
    if med_excl:
        mca_sst["MED"] += f" (excluding the {med_excl})"

    rows = [
        ("**MCA SST domain** (predictor; also the basin index of the ACC gate)",
         mca_sst),
        ("**Sahel rainfall domain** (predictand; land only)",
         {b: sahel for b in BASINS}),
        ("**West Africa footprint-structure domain** (pattern correlation of the footprint)",
         {b: waf for b in BASINS}),
        ("**Large-scale mechanism domain** — field",
         {b: (f"{fmt_box(tm['mechanism_sectors'][b]['box'])}<br>"
              f"{_fields(tm['mechanism_sectors'][b]['fields'])}") for b in BASINS}),
        ("**Local mechanism domain** — field (also the mean-state bias domain)",
         {b: (f"{fmt_box(tm['mechanism_sectors_local'][b]['box'])}<br>"
              f"{_fields(tm['mechanism_sectors_local'][b]['fields'])}") for b in BASINS}),
    ]

    hdr = (f"**Table S3.** Analysis domains, one row per use and one column per basin, as "
           f"`config/config.yaml` defines them. Longitudes follow the −180…180 convention. "
           f"The MCA SST domain and the Sahel rainfall domain are the two sides of each "
           f"decomposition; the mechanism domains were pre-registered (results-blind) from the "
           f"physical pathway of each teleconnection. Everything is evaluated over the common "
           f"JAS window {per['year_start']}–{per['year_end']} on a 1° grid. The maps of Figs. 2, 5, "
           f"S2, S5 and S8 are drawn over a fixed aspect ratio and their extent can therefore be "
           f"slightly smaller than the domains listed here.")
    cols = ["Use"] + [BASIN_NAME[b] for b in BASINS]
    out = [hdr, "", "| " + " | ".join(cols) + " |", "|" + "|".join(["---"] * len(cols)) + "|"]
    out += ["| " + " | ".join([use] + [vals[b] for b in BASINS]) + " |" for use, vals in rows]
    doc = "\n".join(out) + "\n"

    dest = C.repo_root() / "docs" / "tables" / "table_S3_domains.md"
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(doc)
    print(doc)
    print(f"OK -> {dest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
