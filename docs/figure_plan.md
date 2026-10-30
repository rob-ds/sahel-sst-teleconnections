# Plan de figuras (D-14)

> **Aprobado 2026-06-15.** Acompaña a D-12 (métricas objetivas + opción A) y D-13 (diseño
> per-cuenca + cubo de leads). Principio rector dado el tamaño del cubo (3 cuencas × 3 leads ×
> 18 sistemas / 9 centros):
>
> **Manuscrito = destilado** (observación + composite multi-modelo + las dos figuras de síntesis).
> **Suplementario = cubo completo** (todos los sistemas × cuencas × leads) + robustez.
>
> Las figuras de síntesis **F6/F7 quedan abiertas** a refinar cuando haya resultados.

> **Renumbering of 2026-10-30 (current; supersedes every number below where they differ).** The
> regions figure moves to the main text following the co-author review: `figS1 -> fig1`,
> `fig1..fig9 -> fig2..fig10`, `figS2..figS20 -> figS1..figS19`. In this document only the list
> "Emitted" of the supplement and the trend caution use the new numbers. The dated banners,
> the table of the main text and the dated decision sections keep the numbering of their date; map
> them by content. The planned "S19+" entries are unrelated to the emitted figS18/figS19 (sliding
> windows). CSV dumps kept their names (`fig7_stats.csv` belongs to `fig8_...png`).
> ⚠️ This gives 10 figures + Table 1 = 11 display items, above the AAS limit of 10 noted below,
> the reason the regions figure had been moved to the supplement on 2026-06-25.

## Cubo de análisis

`sistemas (9 centros × 2 versiones) × cuencas (PAC, ATL, MED) × leads (1–3, JAS completo)`. Cada celda:
**MCA propio** (opción A, `U_sist`) → fidelidad (M1 congruencia/pattern-corr; M2 rUV+SCF) y
**ACC** de lluvia JAS (D-10) → skill. Gate del cribado **per `(cuenca, lead)`** (D-13).

## Las 4 métricas (D-12)

- **M1** fidelidad de patrón — congruencia (robusta al signo) primaria + pattern-corr centrada;
  **faro = footprint de precip** (caja SAHEL); circulación = diagnóstico de mecanismo (escalar).
- **M2** acoplamiento — `rUV = corr(U_sist, V_sist)` + SCF, vs obs.
- **M3** puente — **scatter fidelidad(precip)↔ACC**, resultado central.
- **M4** incertidumbre — bootstrap años+miembros (CIs); media de ensemble vs miembros; centro y
  lead **no-independientes**.

### Dominios de las métricas
SST → caja de cuenca (+ global diagnóstico). Precip (faro) → caja SAHEL (tierra). **Mecanismo →
sectores por cuenca pre-registrados, métrica ponderada por `|Rg_obs|` + cos(lat) + máscara**
(`config.yaml: teleconnection_metrics`). **Dos firmas por cuenca, según el TIPO de mecanismo** (D-17):
GRAN ESCALA — PAC χ₂₀₀ (dinámico), ATL/MED uvq₈₅₀ (húmedo); LOCAL — −∇·(qv)₈₅₀ uniforme en las tres
(2026-06-22; `−∇·v₈₅₀` de masa = robustez suplementaria).

## Manuscrito (8 figuras + Tabla 1 = 9 display items; AAS ≤10)

> **Renumeración (2026-06-24).** Se inserta **F5 = amplitud/RPC** tras el Taylor (F4) y se añade
> **F9 = sesgo de estado medio**. Las antiguas F5–F7 (footprint, trayectorias, síntesis) pasan a
> **F6–F8**. Las entradas ADR D-17/D-23 se escribieron antes de insertar F5 y llaman "F8" al sesgo de
> estado medio (ahora **F9**) — mapear por contenido al montar el manuscrito.
> **(2026-06-25)** Alineados a F1–F9 los nombres de salida y títulos de los scripts emisores
> (`09`→`fig8`, `10`→`fig7`, `17`→`fig6`, `25`→`fig9`) y renombrado el token CLI `09 --layout f7`→`f8`
> (salida auxiliar `scatter_F7_causal`→`scatter_F8_causal`). **Las secciones de decisiones FECHADAS más
> abajo conservan la numeración PRE-renumeración** (leer con el mapeo de arriba; el cuadro F1–F9 es la fuente).

> **F1 → SUPLEMENTARIO + cascada a numeración de manuscrito (2026-06-25, por formato AAS).** AAS limita
> a **≤10 display items**; F1–F9 + Tabla 1 = 10, al límite. **F1 (regiones y diseño) baja al suplementario**
> (→ **S0**; se conserva el panel **B** = dominios de mecanismo), dejando el cuerpo en **8 figuras + Tabla 1
> = 9**. **Disco y scripts emisores CASCADEADOS** a la numeración de manuscrito (el ID de archivo = nº de
> figura). Mapeo aplicado: `fig2→fig1 (obs) · fig3→fig2 (mech) · fig4→fig3 (taylor) · fig5→fig4 (rpc) ·
> fig6→fig5 (systems) · fig7→fig6 (trajectories) · fig8→fig7 (synthesis) · fig9→fig8 (meanstate)`;
> `fig1_regions→figS0_regions` (luego **→figS1_regions** en la reconciliación 06-29). Tokens internos vueltos **content-based** para no volver a renumerar
> (`09 --layout synthesis`; salida auxiliar `scatter_causal`). Esto **deroga** el plan de "dos espacios de
> nombres / no re-cascadar" de la nota previa. ⚠️ El número **rotulado dentro** de cada PNG sigue siendo el
> viejo hasta la **regeneración a ≥300 DPI** previa al envío (los scripts ya emiten el número correcto).

> **CASCADA C — a2 = figura propia F9 (2026-06-29, EJECUTADA).** Elegida la Ruta C; **el orden de Results NO
> cambia**. Mapeo final aplicado a archivos en `figures/diagnostic/` y a emisores (`out=`):
> `fig5 footprint→F4 · fig6 trayectorias→F5 · fig7 sintesis→F6 · fig8 mean-state→F7 · fig4 amplitud/RPC→F8 ·
> NUEVA a2→F9`. F1/F2/F3 sin cambio; **S0 sin cambio**. **Cuerpo = 9 figuras + Tabla 1 = 10 display items**;
> orden de cita 1→9 **monotono**. **Numeros embebidos** (suptitle "Figure N") **ELIMINADOS** de TODAS las de
> cuerpo — el numero vive solo en el caption. **DPI:** mapas (F1/F2/F4) 300; scatter/diagramas
> (F3/F5/F6/F7/F8/F9) 600. El archivo del footprint se renombro `fig5_systems_teleconnections →
> fig4_system_teleconnections` (su contenido es el **espejo de sistemas de F1** — SST composite | footprint |
> U,V — no solo footprint). **F9** = `fig9_rain_skill_closure.png` (`scripts/30_fig9_rain_skill.py`): (a)
> scatter fidelidad→skill de lluvia ACC(Z) con r parcial|ACC-SST + IC95; (b) barras `fid|sst` vs `sst|fid` con
> IC95 (colapso del predictor). Notacion **Z** = coef. de expansion de respuesta (V en la literatura; Z para no
> chocar con el viento V). **La tabla de abajo conserva las etiquetas PRE-C** (F4=amplitud, F5=footprint, …);
> leer con este mapeo. **Fuente de verdad del mapeo vigente = este banner + `docs/manuscript_brief.md` §6.**

| Fig (= archivo) | Contenido | Encarna | Notas |
|----|-----------|---------|-------|
| **F1** | Teleconexiones **observadas** (benchmark) (`scripts/18_fig1_obs_teleconnections.py`, draft 2026-06-19), filas PAC/ATL/MED: SST homogénea (sobre U) \| footprint precip Sahel \| series `U`,`V` con `rUV`/SCF anotados. Solo obs (OISST/GPCC). | M2 | implementada |
| **F2** | **Mecanismo observado (ERA5), dos firmas por cuenca** (`scripts/15_fig2_mechanism_obs.py`, draft 2026-06-19): fila1 = [PAC χ₂₀₀ pan-tropical (ancho) \| PAC −∇·(qv)₈₅₀ en gama propia PuOr]; fila2 = [ATL \| MED] grandes, quiver flujo uvq₈₅₀ + shading −∇·(qv)₈₅₀ + caja local dashed. Stippling uniforme (perm+FDR). NO homogénea. | vía física | implementada · D-14 (anotar % sig por panel) |
| **F3** | Cribado SST (D-10) (`scripts/20_fig4b_taylor_msss.py`, draft 2026-06-19): **Taylor del índice SST con MSSS integrado** — ángulo=correlación, radio=σ-ratio, **contornos=MSSS** (= 1−(RMSE/σ)², iso-MSSS=iso-RMSE; distancia a ★=RMSE), punto=sistema×lead (tamaño=lead), relleno=pasa gate. Una figura reúne R+amplitud+RMSE+MSSS+lead+gate. **Suplementario** (`scripts/19_fig4_screening.py`): matrices sistema×lead de ACC y MSSS con valores exactos + gate gris. | D-10/D-13 | implementada |
| **F4** | **Amplitud y calibración (RPC / señal-ruido)** (`scripts/28_rpc_amplitude.py`, 2026-06-24): scatter **σ-ratio ↔ RPC** por sistema×lead (tamaño=lead, marcador=cuenca) + mediana de cuenca con IC95. Tres regímenes: **MED** σ-ratio bajo pero **RPC≈1 y MSSS en el techo** ((R−a)²≈0.01 → amplitud cosmética/**calibrable**); **ATL overconfident robusto** (RPC 0.60 [0.23,0.86], σ-ratio OK → fallo de **fidelidad**, no de amplitud); **PAC** calibrada, amplitud plena. Cierra **D-19** (la amplitud no es criterio de gate; NO circular). MOS descartado. | D-19/D-24 | **nuevo (2026-06-24)** |
| **F5** | Footprint de precip destilado (`scripts/17_fig5_footprint.py`, draft 2026-06-19): **obs \| composite multi-modelo** (gate-passers) por cuenca, congruencia anotada (PAC +0.67, ATL +0.57, MED ~+0.6 → **se reproduce ~igual en las tres = NO discrimina**; el discriminador es el mecanismo). Diferencia → suplementario (`--with-diff`). Sin stippling: la significación de M1 es a nivel de **modo** (SCF/rUV MC) y **patrón** (congruencia/bootstrap), no punto a punto (footprint ~0-1% campo-sig, derivada ruidosa a n=24; test de campo si lo pide un revisor). | M1 (faro) | re-enfocado |
| **F6** | **COMPUESTO (2026-06-18)**: panel por cuenca; ARRIBA = trayectorias en skill×footprint (nube de todos los modelos×leads, tamaño∝1/lag, color=mecanismo; + flecha del **multi-modelo medio** L1→L3, translúcida) ; ABAJO = **fingerprint** sistemas×lead de esa cuenca (color=mecanismo, nº=valor; gris=no pasa gate). Una sola barra de color. Da agregado **e** individual. `scripts/10_trajectories.py --fingerprint` | M3 | **nuevo · resuelto** |
| **F7** | **Síntesis del mecanismo, DOS paneles** (`scripts/09_scatter_mechanism.py --layout synthesis`, 2026-06-22): **(a)** enlace causal mecanismo(media)→footprint; **(b)** coherencia gran escala vs local. Color=cuenca, tamaño=lead, **relleno=media robusta (IC95∌0)**, **barras=IC95** (en (a) media+footprint; en (b) por firma). La coherencia (validación de la media + descomposición) entra aquí como panel (b), NO como figura aparte/suplementario. | M3/síntesis | **nuevo · resuelto** |
| **F8** | **El sesgo de estado medio degrada la teleconexión más allá del skill SST** (`scripts/25_fig8_meanstate_bias.py`, 2026-06-24; D-23): added-variable plot por cuenca — x = sesgo de `mfc_clim=−∇·(q̄V̄)` (residual\|ACC), y = fidelidad de mecanismo (residual\|ACC); **r parcial\|ACC PAC −0.60 / ATL −0.69 / MED −0.70** (n=42/cuenca). Mismo lenguaje visual que F6/F7 (tamaño=lead, relleno=robusto, barras IC95). Explica el "skill≠fidelidad" y, con D-24, distingue MED (amplitud calibrable) de ATL (fallo de fidelidad). Descomposición del budget (termo/dinámico/transitorio, `scripts/26_`) y variantes q̄/wind → suplementario. | D-23 | **nuevo (2026-06-24)** |

**El mecanismo de los sistemas** no va como mapas al manuscrito: entra como **escalar** (congruencia
de circulación) en F7/Taylor; los **mapas** completos van al suplementario (**S15**, ver lista reconciliada).

## Suplementario

> **RECONCILIADO 2026-06-29 — numeración FÍSICA (= la que emiten los scripts), deroga el plan viejo
> por-categorías (S0–S11).** Anclas **S1–S13 bloqueadas** (el nombre de archivo lo fija el emisor; no
> renumerar): `figS1_regions` · `figS2_screening` · `figS3–figS11` (systems SST/precip/series × leads
> 1–3) · `figS12/figS13` (F5 por firma) · `figS14` (**mecanismo de sistemas, espejo F2**) · `figS15`
> (F6 detrend) · `figS16` (F7 budget) · `figS17` (F8 RPC-decomp) · `figS18` (F9 detrend). **S19+ es legacy
> aún no emitido** → orden por asociación con la figura de cuerpo, **reordenable** sin coste.
> **2026-06-30 (storytelling):** el **mecanismo de sistemas pasa a S14** (clúster de mecanismo, se
> referencia tras F6); F6-detrend/budget/RPC/F9-detrend **bajan +1 → S15/S16/S17/S18**.
> **Figuras = Fig Sx; TABLAS = secuencia propia Table Sx:** la gate-sensitivity sale de la numeración de
> figuras (era "table_S16") y pasa a **Table S1**. Tablas: **Table S1** gate · **S2** sistemas-sensibilidad ·
> **S3** procedencia (ver sección de tablas).

**Emitted (S1–S17; the former S1 is now F1):**
- **F1** — **Regiones y diseño** (ex-S1, promoted to the main text on 2026-10-30; `scripts/16_fig1_regions.py` →
  `fig1_regions`): (A) mundo = 3 cuencas SST + Sahel; (B) África O. = dominios de mecanismo gran escala
  (– –) y local (· ·) [**panel clave**]; (C) esquema del cubo. Orientación; no es display item del cuerpo.
- **S1** — **Cribado SST = matrices** sistema×lead de ACC y MSSS con valores + gate gris
  (`scripts/19_fig4_screening.py` → `figS1_screening`). Compañera de F4 (Taylor).
- **S2 / S3 / S4** — **Sistemas, lead 1** (espejo individual de F5; `scripts/31_/32_/33_`):
  S2 = SST homogénea + stippling per-system (`figS2_systems_sst_L1`) · S3 = footprint precip, sin
  stippling (`figS3_systems_precip_L1`) · S4 = series U,V + obs, `rU`/`rV` por celda (`figS4_systems_series_L1`).
- **S5 / S6 / S7** — Ídem **lead 2** (`figS5/figS6/figS7`).
- **S8 / S9 / S10** — Ídem **lead 3** (`figS8/figS9/figS10`). La batería L1–L3 documenta la erosión de
  la teleconexión con el lead (suplemento online, sin coste de páginas).
- **S11 / S12** — **Réplicas de F6 por FIRMA de mecanismo** (`scripts/10_trajectories.py --metric
  large` / `local`): S11 = gran escala (`figS11_…_large`) · S12 = local (`figS12_…_local`). Mismo
  lenguaje visual que F6. **El sello de robustez (esquina negra) es específico de la métrica de cada
  figura**: F6 = combinada (`mean_lo > 0` de `mechanism_boot_combined`); S11/S12 = la firma individual
  (`mech_congruence_lo > 0` de su bootstrap propio). **Una celda robusta en la combinada NO tiene por qué
  serlo en cada firma** — ej. PAC/L1 `bom_s2`: gran escala +0.98 [+0.90,…] robusta, local +0.31 [−0.04,…]
  **no** robusta → media +0.61 [+0.37,…] robusta. El sello revela **qué firma sostiene la robustez**;
  frase de caption acordada (`manuscript_brief.md` §6, Fig 6) para **preempción de revisor**.
- **S13** — **Mecanismo de los SISTEMAS, espejo de F3** (`scripts/35_figS14_systems_mechanism.py` →
  `figS13_systems_mechanism`): media **one-model-one-vote** de los gate-passers a lead 1, cada sistema
  regresado sobre su PROPIO U; layout idéntico a F3 (PAC χ₂₀₀ Walker ancho; fila 2 PAC-local / ATL / MED
  con quiver uvq₈₅₀). **Stippling = acuerdo de signo ≥2/3** (análogo multi-modelo de la significación de
  F3). Excluye sistemas sin q850 (NCEP) en los paneles de humedad → n=16 (χ₂₀₀) / 15 / 15 / 14. Muestra
  *visualmente* que los sistemas **reproducen la celda de Walker** de PAC; cierra el hueco "los campos de
  mecanismo de los sistemas no se ven en ningún sitio" (F6/F7 solo dan el escalar). **Colocada en S13
  (storytelling): clúster de mecanismo, se referencia tras F7.** El **toggle** uvq↔uv (pre-fix) **se
  retira** (S15-budget ya da la atribución dinámica).
- **S14** — **Réplica detrend de F7** (atribución interanual; `scripts/09_scatter_mechanism.py --layout
  synthesis --detrend` → `figS14_mechanism_synthesis_detrend`): mismo formato que F7, mecanismo combinado
  sin tendencia, 45 celdas/cuenca. El enlace causal (panel a) **aguanta sin tendencia** (r = +0.689 sobre
  las 120 celdas que pasan el gate) y **MED refuerza** hacia el cluster robusto (9/45 robustas) → la
  cadena es **interanual**, no artefacto de baja frecuencia (tendencia + decadal/AMV). **Condicionada: se
  queda solo si el cuerpo la menciona**; cita `(Fig S14)`.
- **S15** — **Descomposición del moisture budget del sesgo de estado medio** (suplementaria de F8;
  `scripts/26_fig8supp_budget.py` → `figS15_budget_mech`): matriz 4 términos × 3 cuencas (added-variable
  plots; `mfc = termo + dinámico + transitorio`). **Resultado: la degradación es DINÁMICA** — la fila
  dinámica −∇·(q̄·δV̄) reproduce el total en las tres cuencas (r parcial −0.59/−0.72/−0.66) mientras la
  termodinámica es plana/inconsistente (−0.55/+0.05/−0.26). Mismo lenguaje visual que F8.
  Cita `(Fig S15)` en `manuscript_brief.md` / `methods_brief.md`.
- **S16** — **Descomposición RPC + robustez a ensemble finito** (suplementaria de F9;
  `scripts/28_rpc_amplitude.py --supp` → `figS16_rpc_decomp`): dos paneles. **(a)** ACC vs PC (diagonal =
  RPC 1) descompone cada régimen — **ATL bajo la diagonal** (PC>ACC → overconfident), **MED sobre ella**
  (RPC≈1), **PAC** alto en ambos; relleno = veredicto RPC robusto como en F9. **(b)** RPC crudo vs
  **corregido por tamaño de ensemble** (desesgar σ_sig² con σ_noise²/N; Eade 2014 / Scaife & Smith 2018):
  la corrección es **despreciable** (S/N alto del índice SST; medianas se mueven ≤0.04, ninguna celda
  cruza RPC=1) → **la overconfidence de ATL NO es artefacto de ensemble finito**. Cita `(Fig S16)` en
  `manuscript_brief.md` (punto de overconfidence de ATL).
- **S17** — **Réplica detrend de F10** (robustez interanual del cierre; `scripts/30_fig9_rain_skill.py
  --detrend` → `figS17_rain_skill_detrend`): mismos dos paneles sobre datos detrendados (partición
  `detrend-45`). El cierre fidelidad→skill es **robustamente interanual para PAC** (r parcial|ACC +0.705
  [+0.381, +0.875]); ATL (+0.180 [−0.099, +0.506]) y MED (+0.119 [−0.348, +0.581]) no son robustos (IC
  cruza 0); al pool **se atenúa** (+0.169 [−0.120, +0.445], p = 0.051; pool-within +0.209 [−0.086,
  +0.471]). 45 celdas/cuenca (regenerado 2026-09-14 tras corregir las claves ECCC de la cadena detrend;
  antes 39/cuenca). **Encuadre sobrio deliberado:** se reporta la atenuación, NO se interpreta. **Cautela
  (norma de todo el manuscrito):** sobre 1993–2016 el detrend lineal quita baja frecuencia que **confunde
  tendencia con decadal/AMV** (no separables) → NO atribuir a "tendencia forzada". La
  descomposición/atribución trend-vs-interanual es de un **companion paper (en preparación, Paper 2)**
  que cita éste; el cuerpo hace forward-reference. *Solo se queda si el cuerpo la menciona.* Cita `(Fig
  S17)` en `manuscript_brief.md`.

> **CAUTELA "TREND" — norma de todo el manuscrito (2026-06-30).** Sobre **1993–2016 (24 años)** el detrend
> lineal elimina baja frecuencia que **mezcla la tendencia de calentamiento con variabilidad decadal–
> multidecadal (AMV/AMO)** — **no separables** en esta ventana. En todo el manuscrito y captions, NO
> atribuir resultados sensibles al detrend a "una tendencia"; redactar como *"baja frecuencia (tendencia +
> decadal)"* y evitar atribución a forzamiento. La atribución forzado-vs-interno es de **Paper 2 (en
> preparación)** que cita éste. Aplica también a S14 (réplica detrend de F7, lenguaje suavizado).

**Tablas suplementarias (secuencia propia Table Sx; renumeradas 2026-09-28).** Cuerpo = **Tabla 1**
(los 16 sistemas analizados, una fila por sistema y versión; `21_table1_systems.py` →
`table1_systems.md`).
- **Table S1** — **Gate-sensitivity** (`scripts/27_gate_sensitivity.py` → `docs/table_S1_gate_sensitivity.md`
  + CSV; ↔F3): ACC vs ACC+σ-ratio vs ACC+MSSS → veredicto por cuenca invariante (Pacífico tropical
  100/100/100% · Atlántico tropical 0/0/0% · Mediterráneo 19/26/19% robusto). *Renombrada desde la
  antigua "table_S16" al pasar a secuencia de tablas.*
- **Table S2** — **Procedencia de datos** (`scripts/table_provenance.py` → `table_S2_data_provenance.md`):
  GPCC v2022, NOAA OISST, HadISST1, ERA5, C3S multi-sistema; versión/DOI/resolución/acceso (obs desde
  `data_provenance.json`; celda vacía = el manifiesto no lo lleva). *Era la S3 hasta 2026-09-28.*
- **Table S3** — **Dominios de análisis** (`scripts/table_domains.py` → `table_S3_domains.md`): una fila
  por uso (predictor MCA, predictando Sahel, estructura del footprint, mecanismo de gran escala y local
  —también sesgo de estado medio—, dominio de display) × una columna por cuenca, leídos de
  `config/config.yaml`.
- *La antigua **Table S2, "Sistemas, versiones de sensibilidad"** se retiró (2026-09-28): las segundas
  versiones por centro están ahora en la propia Tabla 1, que pasó de 10 a 16 filas.*

**Legacy / planificadas (figuras S19+, orden propuesto · reordenable):**
- *(El **toggle uvq850↔uv850** (`13_toggle_moisture.py`, pre-fix) se **retira**: S16-budget ya da la
  atribución dinámica correcta; el toggle solo añadiría una contradicción pre-fix.)*
- **S19** — Acoplamiento `rUZ` y SCF (tablas/barras) vs obs, todo el cubo (M2; ↔F1).
- **S20** — Flujo PRISMA de inclusión (D-11) + Tablas de atributos de sistemas.
- **S21** — Sensibilidad por versión/centro (D-11): primaria vs sensibilidad.
- **S22** — Media de ensemble vs distribución entre miembros (M4): CIs/bootstrap; spread/fiabilidad.
- **S23** — Taylor completos (SST y fidelidad de patrón).

## Decisiones resueltas (2026-06-15)
- Lead representativo para F3/F5: **corto + largo** en paralelo (contraste).
- Destilado de F5: **composite multi-modelo** (de los que pasan gate por-cuenca) + ilustrativos al suplementario.
- F3 mecanismo en **manuscrito** (bloques a–c por cuenca, variables propias).
- F4 (cribado) y F7 (predecibilidad) **separadas** (input vs resultado).

## Decisiones resueltas (2026-06-18)
- **F6/F7 cerrados** (ver tabla): F6 = compuesto trayectorias+fingerprint por cuenca; F7 = enlace causal
  mecanismo→footprint (panel b). El **fingerprint queda integrado en F6** (no figura aparte).
- **Convención GLOBAL de tamaño**: marcador más grande = **menos lag** (lead 1 mayor). Celdas/puntos
  individuales **opacos** (concuerdan con la barra de color); el **multi-modelo medio** lleva transparencia.
- Gate ACC en el fingerprint: celdas que no pasan en **gris** (conservando el nº) — revisable a contorno
  en pulido. Anotar ncep_s2 ATL/MED (sin q850 → no evaluable) en pulido.

## Abierto / pendiente
- **Incertidumbre del mecanismo**: ✅ bootstrap combinado implementado (`14_bootstrap_combined.py`, IC95 +
  crosses_zero por celda, n-boot=1000 desde 2026-09-14; antes 300). Resultado **POST-fix del flujo de humedad (D-18, 06-22)** —
  robustamente positivas (combinado): **PAC 45/45**, **ATL 0/45**, **MED 9/45** (señal completa, 4 centros europeos), **MED 9/45** en detrend (interanual, reforzado). ⚠️ Los **51/54 · 0/51 · 0/51**
  citados abajo y en ADR D-17 son **PRE-fix** (obsoletos, ver D-18). En el fingerprint de F6→F7 las
  celdas con IC∌0 se marcan con borde.
- **Color de síntesis**: `Spectral_r` (divergente sin blanco), números del fingerprint en negro. F7 aislado =
  `scatter_causal.png` (panel b). Tamaño: + grande = menos lag.
- Pulido D-14 (cocina de plotting, PyCharm): leyendas, fuentes, DPI, paletas finales.

## Decisiones resueltas (2026-06-19) — mecanismo de dos firmas (ver D-17)
- **Dos firmas por cuenca, sin jerarquía**: GRAN ESCALA (conducto) + LOCAL (respuesta sobre el Sahel).
  La variable matcha el TIPO de mecanismo: **PAC dinámico** (χ₂₀₀ gran escala, sin q; local −∇·(qv)₈₅₀
  unif. 2026-06-22); **ATL/MED húmedos**
  (uvq₈₅₀ / −∇·(qv)₈₅₀, q en ambas). No "variable independiente": fidelidad a la física documentada.
- **Métrica combinada = MEDIA** (titular, F6/F7; decidido por bootstrap combinado — el mínimo lo
  tumba la firma local ruidosa: PAC 5/54 vs media 51/54 robustas); mín/large/local al suplementario
  (flag `--metric`). En F6 las celdas robustas (IC no cruza 0) se resaltan con **borde** (`--ic-mark`).
- **Scatter de COHERENCIA** (gran escala vs local): PAC cierra ambas; ATL/MED débiles/fallan.
  **RESUELTO (2026-06-22): entra como panel (b) de F7** (`09_ --layout synthesis`); el standalone
  `12_scatter_coherence.py` queda como utilidad (suplementario/detrend).
- **Atribución dinámica vs termodinámica — toggle uvq850↔uv850** (`13_toggle_moisture.py`):
  ~~(PRE-fix: el viento se reproduce y la humedad rompe, ATL Δq +0.38 / MED Δq +0.68)~~ **OBSOLETO** —
  post-fix D-18: meter q **NO rompe** (ATL Δq −0.01, MED +0.16, sin invertir signo); el fallo es
  **dinámico** (sesgo de viento medio δV̄, D-23). **RETIRADO del suplemento (2026-06-30):** S16-budget ya
  da la atribución dinámica correcta; el toggle (pre-fix) solo añadiría contradicción.
- **Incertidumbre del mecanismo**: ~~(PRE-fix: PAC 51/54 · ATL 0/51 · MED 0/51)~~ **OBSOLETO** — ver
  arriba: post-fix (D-18) combinado **PAC 45/45 · ATL 0/45 · MED 9/45** (full) / **9/45** (detrend).
- Renombrado de cuencas **ETPAC→PAC, ETATL→ATL** (fuera el prefijo Eastern Tropical).
