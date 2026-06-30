#!/usr/bin/env python
"""Table 1 + Table S2 — descripción de los sistemas, desde `docs/tables/systems_meta.yaml`.

DOS ficheros (D-11): **Table 1** (cuerpo) = versiones PRIMARIAS (operativas) →
`table1_systems.md`; **Table S2** (suplemento) = versiones de SENSIBILIDAD (segunda versión por
centro) → `table_S2_systems_sensitivity.md`. Formato: centro-sistema · periodo · inicialización ·
ensemble · atmósfera (modelo, res) · océano (modelo, res) · referencia. `†` = dato a verificar.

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

    # --- Table S2 (suplemento): versiones de SENSIBILIDAD ---
    hdrS2 = (f"**Tabla S2.** Versiones de **sensibilidad** (generación previa) de cada centro — "
             f"soporte de la robustez 'dos versiones por centro' (D-11); complementa la Tabla 1. "
             f"Misma ventana común {ys}–{ye}. † = dato pendiente de verificar.")
    docS2 = hdrS2 + "\n\n" + _table(meta["sensitivity"]) + "\n"
    out2 = tdir / "table_S2_systems_sensitivity.md"
    out2.write_text(docS2)

    print(doc1 + "\n\n" + docS2)
    print(f"\nOK -> {out1}  ({len(meta['primary'])} primarias)")
    print(f"OK -> {out2}  ({len(meta['sensitivity'])} sensibilidad)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
