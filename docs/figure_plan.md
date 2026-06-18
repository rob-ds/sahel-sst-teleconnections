# Plan de figuras (D-14)

> **Aprobado 2026-06-15.** Acompaña a D-12 (métricas objetivas + opción A) y D-13 (diseño
> per-cuenca + cubo de leads). Principio rector dado el tamaño del cubo (3 cuencas × 3 leads ×
> 18 sistemas / 9 centros):
>
> **Manuscrito = destilado** (observación + composite multi-modelo + las dos figuras de síntesis).
> **Suplementario = cubo completo** (todos los sistemas × cuencas × leads) + robustez.
>
> Las figuras de síntesis **F6/F7 quedan abiertas** a refinar cuando haya resultados.

## Cubo de análisis

`sistemas (9 centros × 2 versiones) × cuencas (ETPAC, ETATL, MED) × leads (1–3, JAS completo)`. Cada celda:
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
(`config.yaml: teleconnection_metrics`). Cada cuenca con SUS variables (no todas las teleconexiones
se explican igual): PAC = χ200/viento divergente; ATL = uvq850; MED = vq850/q850; todas + mslp.

## Manuscrito (7 figuras)

| Fig | Contenido | Encarna | Notas |
|----|-----------|---------|-------|
| **F1** | Regiones y diseño: 3 cuencas SST + caja Sahel + dominios de métrica; mini-esquema del cubo y de los dos ejes (proceso vs timing). | orientación | nuevo |
| **F2** | Teleconexiones **observadas** (benchmark), filas PAC/ATL/MED: patrón SST homogéneo \| footprint precip Sahel \| series `U`,`V` con `rUV`/SCF. | M2 | original (condensado) |
| **F3** | **Mecanismo observado (ERA5)**, **tres bloques a–c, uno por cuenca, cada uno con SUS variables** (PAC χ200; ATL uvq850; MED vq850+mslp). NO homogénea. | vía física | original (re-enfocado) |
| **F4** | Cribado SST (D-10) destilado: matriz `sistema × lead` (3 paneles cuenca) del índice de skill SST (área campo-significativa + MSSS) con el gate marcado + Taylor SST. | D-10/D-13 | mejorado |
| **F5** | Fidelidad destilada: **solo footprint de precip** (variable común) — obs vs composite multi-modelo vs diferencia, con congruencia anotada. | M1 (faro) | re-enfocado |
| **F6** | **COMPUESTO (2026-06-18)**: panel por cuenca; ARRIBA = trayectorias en skill×footprint (nube de todos los modelos×leads, tamaño∝1/lag, color=mecanismo; + flecha del **multi-modelo medio** L1→L3, translúcida) ; ABAJO = **fingerprint** sistemas×lead de esa cuenca (color=mecanismo, nº=valor; gris=no pasa gate). Una sola barra de color. Da agregado **e** individual. `scripts/10_trajectories.py --fingerprint` | M3 | **nuevo · resuelto** |
| **F7** | **Enlace causal (2026-06-18)**: scatter X=fidelidad de **mecanismo** → Y=fidelidad de **footprint** (estructura), color=cuenca, tamaño∝1/lag, ajuste sobre las que pasan gate. = panel (b) de `scripts/09_scatter_mechanism.py`. Demuestra que el mecanismo media SST→lluvia. | M3/síntesis | **nuevo · resuelto** |

**El mecanismo de los sistemas** no va como mapas al manuscrito: entra como **escalar** (congruencia
de circulación) en F7/Taylor; los **mapas** completos van al suplementario (S4).

## Suplementario

- **S1** — Flujo PRISMA de inclusión (D-11) + Tablas 1–2 (atributos de sistemas).
- **S2** — ACC SST completo: todo sistema × cuenca × lead.
- **S3** — Footprints + diferencias (SST y precip) completos: todo sistema × cuenca × lead.
- **S4** — **Mecanismo completo por cuenca con SUS variables** (PAC χ200; ATL uvq850; MED vq850/mslp),
  todos los sistemas (lead representativo).
- **S5** — Acoplamiento `rUV` y SCF (tablas/barras) vs obs, todo el cubo (M2).
- **S6** — Sensibilidad por versión (D-11): primaria vs sensibilidad por centro.
- **S7** — Robustez D-10: nivel de significancia (0.01/0.05/0.10), umbral de área, crudo vs filtrado,
  ACC vs MSSS.
- **S8** — Media de ensemble vs distribución entre miembros (M4): CIs/bootstrap; spread/fiabilidad.
- **S9** — Taylor completos (SST y fidelidad de patrón).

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
  en pulido. Anotar ncep_s2 ETATL/MED (sin q850 → no evaluable) en pulido.

## Abierto / pendiente
- **Incertidumbre del mecanismo**: ✅ bootstrap implementado (`11_bootstrap_mechanism.py`, IC95 + crosses_zero
  por celda). Resultado: mecanismo significativo **ETPAC 51/54**, **ETATL 0/51**, **MED 0/51** (señal completa).
  FALTA solo **mostrarlo** en las figuras (marcar en el fingerprint de F6 las celdas con IC que cruza 0).
- **Color de síntesis**: `Spectral_r` (divergente sin blanco), números del fingerprint en negro. F7 aislado =
  `scatter_F7_causal.png` (panel b). Tamaño: + grande = menos lag.
- **Blindaje (próxima sesión)**: repetir mecanismo + bootstrap con una **variable SECUNDARIA independiente**
  por cuenca (candidatas: ETPAC ψ₂₀₀ rotacional; ETATL/MED MSLP — o MSLP uniforme) → robustez frente a la
  elección de variable. Decidir variables el 2026-06-19.
- Pulido D-14 (cocina de plotting, PyCharm): leyendas, fuentes, DPI, paletas finales.
