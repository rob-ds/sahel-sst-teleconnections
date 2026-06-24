#!/usr/bin/env python
"""Tabla 1 (manuscrito/suplementario) — descripción de los sistemas, desde `docs/tables/systems_meta.yaml`.

DOS tablas (D-11): S1a = versiones PRIMARIAS (operativas), S1b = versiones de SENSIBILIDAD. Formato
estilo draft: centro-sistema · periodo · inicialización · ensemble · atmósfera (modelo, res) ·
océano (modelo, res) · referencia. Emite Markdown (revisión); `†` = dato a verificar.

Uso:
    python scripts/21_table1_systems.py
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import yaml

from sahelsst import config as C

COLS = [("system", "Centro — sistema"), ("period", "Periodo"), ("init", "Inicialización"),
        ("ensemble", "Ensemble (hindcast)"), ("atm", "Atmósfera (modelo — resolución)"),
        ("ocean", "Océano (modelo — resolución)"), ("reference", "Referencia")]


def _table(rows, title):
    out = [f"**{title}**", "",
           "| " + " | ".join(h for _, h in COLS) + " |",
           "|" + "|".join(["---"] * len(COLS)) + "|"]
    for r in rows:
        cells = []
        for k, _ in COLS:
            if k == "system":
                v = f"{r['centre']} — {r['system']}"
            else:
                v = r.get(k, "") or "—"
            cells.append(str(v).replace("\n", " "))
        line = "| " + " | ".join(cells) + " |"
        if r.get("note"):
            line += ""  # nota va como fila aparte abajo
        out.append(line)
    # notas a pie (por sistema con nota)
    notes = [f"- *{r['centre']} {r['system']}*: {r['note']}" for r in rows if r.get("note")]
    if notes:
        out += ["", "Notas:"] + notes
    return "\n".join(out)


def main() -> int:
    meta = yaml.safe_load((C.repo_root() / "docs" / "tables" / "systems_meta.yaml").read_text())
    per = C.load_config()["period"]
    hdr = (f"**Tabla 1.** Descripción de los sistemas de predicción estacional "
           f"(reforecast común {per['year_start']}–{per['year_end']}, estación JAS). "
           f"Dos versiones por centro (D-11): primarias (operativas) y de sensibilidad. "
           f"† = dato a verificar.")
    s1a = _table(meta["primary"], "Tabla S1a — versiones PRIMARIAS (operativas)")
    s1b = _table(meta["sensitivity"], "Tabla S1b — versiones de SENSIBILIDAD (generación previa)")
    doc = hdr + "\n\n" + s1a + "\n\n" + s1b + "\n"

    out = C.repo_root() / "docs" / "tables" / "table1_systems.md"
    out.write_text(doc)
    print(doc)
    print(f"\nOK -> {out}  ({len(meta['primary'])} primarias · {len(meta['sensitivity'])} sensibilidad)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
