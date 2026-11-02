#!/usr/bin/env python
"""Table 1 — the forecast systems, from `docs/tables/systems_meta.yaml`.

One row per system AS ANALYSED: the 16 systems of the analysis cube, both versions of a
centre where both are in, in the Table 1 order. Columns: centre-system, version (operational
at the CDS catalogue snapshot or previous generation), period, initialisation, ensemble,
atmosphere (model, res), ocean (model, res), reference. `†` = to be verified.

Two sources of truth, joined on the internal system key:
  - `src/sahelsst/systems.py` (`TABLE1_ORDER`) decides WHICH systems and in what order; it is
    the same list the figures label their rows with.
  - `systems_meta.yaml` only carries each system's metadata.
The join is checked both ways and the script aborts on any mismatch, so the table can never
drift from the cube. `ukmo_s605` is the one YAML entry outside the cube (see EXCLUDED).

The supplement's old "Table S2, sensitivity versions" was dropped on 2026-09-28; the second
version of each centre now lives in this table instead of in one of its own.

Usage:
    python scripts/21_table1_systems.py
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import yaml

from sahelsst import config as C
from sahelsst import systems as SY

COLS = [("system", "Centre — system"), ("role", "Version"), ("period", "Period"),
        ("init", "Initialisation"), ("ensemble", "Ensemble (hindcast)"),
        ("atm", "Atmosphere (model — resolution)"), ("ocean", "Ocean (model — resolution)"),
        ("reference", "Reference")]

ROLE = {"primary": "operational", "sensitivity": "previous generation"}

# YAML entries that are NOT in the analysis cube, with the reason as a table footnote.
EXCLUDED = {
    "ukmo_s605": "*UKMO*: analysed with GloSea6-GC3.2; the operational GC5.1 version only has "
                 "March starts in the CDS and does not form JAS at leads 1–3 "
                 "(`forecast.analysis_exclude`).",
}


def _table(rows, extra_notes=()):
    out = ["| " + " | ".join(h for _, h in COLS) + " |",
           "|" + "|".join(["---"] * len(COLS)) + "|"]
    for r in rows:
        cells = []
        for k, _ in COLS:
            if k == "system":
                v = f"{r['centre']} — {r['system']}"
            else:
                v = r.get(k, "") or "—"
            cells.append(str(v).replace("\n", " "))
        out.append("| " + " | ".join(cells) + " |")
    notes = [f"- *{r['centre']} {r['system']}*: {r['note']}" for r in rows if r.get("note")]
    notes += [f"- {n}" for n in extra_notes]
    if notes:
        out += ["", "Notes:"] + notes
    return "\n".join(out)


def _by_key(meta) -> dict:
    """Metadata of every YAML entry, keyed by internal system key, with its role attached."""
    out = {}
    for group, entries in meta.items():
        for r in entries:
            if "key" not in r:
                raise SystemExit(f"systems_meta.yaml: entry without 'key': "
                                 f"{r.get('centre')} {r.get('system')}")
            if r["key"] in out:
                raise SystemExit(f"systems_meta.yaml: duplicated key {r['key']}")
            out[r["key"]] = dict(r, role=ROLE.get(group, group))
    return out


def main() -> int:
    argparse.ArgumentParser(description=__doc__,
                            formatter_class=argparse.RawDescriptionHelpFormatter).parse_args()
    meta = yaml.safe_load((C.repo_root() / "docs" / "tables" / "systems_meta.yaml").read_text())
    cfg = C.load_config()
    per = cfg["period"]
    ys, ye = per["year_start"], per["year_end"]
    snap = cfg["forecast"]["snapshot_date"]
    tdir = C.repo_root() / "docs" / "tables"

    by_key = _by_key(meta)
    missing = [k for k in SY.TABLE1_ORDER if k not in by_key]
    if missing:
        raise SystemExit(f"no metadata in systems_meta.yaml for: {', '.join(missing)}")
    extra = [k for k in by_key if k not in SY.TABLE1_ORDER and k not in EXCLUDED]
    if extra:
        raise SystemExit(f"systems_meta.yaml has entries outside the analysis cube and outside "
                         f"EXCLUDED: {', '.join(extra)}")

    rows = [by_key[k] for k in SY.TABLE1_ORDER]
    notes = [EXCLUDED[k] for k in by_key if k in EXCLUDED]

    hdr = (f"**Table 1.** Seasonal forecast systems analysed (common reforecast "
           f"{ys}–{ye}, JAS season): both versions of each centre when both are in, "
           f"{len(rows)} systems in total. *Version* = operational at the snapshot of the "
           f"CDS catalogue ({snap}) or previous generation of the same centre. All analysed over "
           f"the common window {ys}–{ye} (24 years, verified in the cube); *Period* = "
           f"native availability when it exceeds that window. † = value pending verification "
           f"against the literature.")
    doc = hdr + "\n\n" + _table(rows, notes) + "\n"
    out = tdir / "table1_systems.md"
    out.write_text(doc)

    print(doc)
    print(f"\nOK -> {out}  ({len(rows)} systems, order of systems.TABLE1_ORDER)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
