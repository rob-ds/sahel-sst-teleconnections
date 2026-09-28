#!/usr/bin/env python
"""Table 1 — descripción de los sistemas, desde `docs/tables/systems_meta.yaml`.

**Table 1** (cuerpo) = versiones PRIMARIAS (operativas) → `table1_systems.md`. Formato:
centro-sistema · periodo · inicialización · ensemble · atmósfera (modelo, res) · océano
(modelo, res) · referencia. `†` = dato a verificar.

La antigua "Tabla S2, versiones de sensibilidad" se retiró del suplemento (2026-09-28): el
suplemento tiene tres tablas (S1 gate, S2 procedencia de datos, S3 dominios) y las versiones
de sensibilidad ya no se tabulan aparte. `meta["sensitivity"]` sigue en el YAML porque el
resto del pipeline lo usa; aquí ya no se emite.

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


def _table(rows, title=""):
    out = ([f"**{title}**", ""] if title else [])
    out += ["| " + " | ".join(h for _, h in COLS) + " |",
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
    ys, ye = per["year_start"], per["year_end"]
    tdir = C.repo_root() / "docs" / "tables"

    # --- Table 1 (cuerpo): versiones PRIMARIAS / operativas ---
    hdr1 = (f"**Tabla 1.** Sistemas de predicción estacional, versiones **primarias (operativas)** "
            f"(reforecast común {ys}–{ye}, estación JAS). La segunda versión por centro (análisis de "
            f"sensibilidad, D-11) está en la **Tabla S2**. Todos se analizan sobre la ventana común "
            f"{ys}–{ye} (24 años, verificado en el cubo); *Periodo* = disponibilidad nativa cuando "
            f"excede esa ventana. † = dato pendiente de verificar contra literatura.")
    doc1 = hdr1 + "\n\n" + _table(meta["primary"]) + "\n"
    out1 = tdir / "table1_systems.md"
    out1.write_text(doc1)

    print(doc1)
    print(f"\nOK -> {out1}  ({len(meta['primary'])} primarias)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
