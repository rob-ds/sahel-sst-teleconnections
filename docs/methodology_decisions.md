# Registro de decisiones metodológicas (ADR)

> **Note (2026-10-30).** This is a dated log: each entry keeps the figure numbers of its date, and
> those numbers changed several times. Current numbers and the mapping are in `docs/figure_plan.md`.

> **Objetivo:** mismo enfoque científico que el código MATLAB original, pero mejorando
> la metodología donde esté justificado. Cada divergencia respecto a MATLAB se registra
> aquí con su antes/después y su razón, para alimentar la sección *Methods* del artículo
> y las respuestas a revisores.
>
> **Estado de cada decisión:** `propuesta` → `aprobada` → `implementada`.
> Esta es la **entrega (A): auditoría del core** sobre las 10 funciones de
> `MCA_sst_pcp_SAHEL_JAS/MCA_sst_pcp/MCA_functions/`.
>
> **2026-06-03 — D-1 … D-9 APROBADAS** por el autor. **D-10 DECIDIDA** (criterio):
> reemplazar Cochran por **significancia de campo Monte Carlo** (opción A + DOF efectivos C);
> FDR (B) en los mapas; análisis de sensibilidad (D) → **ubicación pendiente** (cuerpo vs
> suplementario; decidir al ver resultados). Licencia: MIT (confirmada). Handle de GitHub:
> pendiente (TODO en CITATION.cff/README). El core ya está listo para implementarse.
>
> **2026-06-04 — D-1 … D-8 IMPLEMENTADAS** en `src/sahelsst/core/` (`mca.py`, `regression.py`,
> `filtering.py`, `masking.py`, `stats.py`, `surrogates.py`). Pendiente: baselines numéricos
> contra MATLAB en `tests/reference/` (cuando haya datos), recálculo de SCF (D-1) sobre datos
> reales, y D-9 (I/O xarray/NetCDF) que se materializa en la fase de preprocesado.
>
> **2026-06-04 — D-10 IMPLEMENTADA** en `src/sahelsst/analysis/sst_skill.py`: significancia de
> campo Monte Carlo (Ebisuzaki acoplado, `core/surrogates.py`) + DOF efectivos (Bretherton 1999)
> + FDR (Wilks 2016) como **puerta primaria de ACC**, y **MSSS/Murphy (1988)** como segunda
> métrica. Diseño acordado: MSSS como **diagnóstico (opción C)** con interruptor `msss_gate=True`
> para subirlo a **puerta dura (opción B)** sin tocar más código. 46 tests en verde (incl. la
> propiedad clave: el test de campo controla los falsos positivos donde el conteo+Cochran
> sobre-rechaza). **Pendiente:** correr sobre datos reales y verificar si los 5 sistemas a lead 1
> se mantienen; ubicación del análisis de sensibilidad (cuerpo vs suplementario).
>
> **2026-06-15 — D-12 y D-13 APROBADAS** (discusión metodológica de la 2ª parte: análisis de
> teleconexiones tras el cribado SST). **D-12:** métricas objetivas de comparación + **opción A
> unificada** (todo el bloque de teleconexión con el coeficiente de expansión **propio** de cada
> caso, `U_sist`; se corrige el `U_obs` impuesto sobre campos de modelo del borrador). **D-13:**
> cribado **per-cuenca** (no AND de las tres) + **conjunto amplio** para el scatter fidelidad↔skill
> + **eje lead** (cubo sistemas × cuencas × leads). Figura síntesis "mapa de
> predecibilidad" queda **abierta** (decidir al ver resultados).
>
> **2026-06-16 — D-16 APROBADA + leads revisados.** Cubo a **leads 1–3** (JAS completo; C3S solo da
> leadtime 1–6, verificado contra CDS) — D-13 actualizada. **D-16** (preprocesado D-9 + convenciones):
> `processed` neutro (anomalías físicas con deriva corregida); **detrend lineal** a todo como switch
> de análisis (primario on, **suplemento = estudio completo off**); precip estandarizada por punto;
> regresión sobre campo-como-entra; baseline 1993–2016. Observaciones primarias (OISST/GPCC) ya en disco.
>
> **2026-06-17 — D-10 EJECUTADA sobre datos reales.** Cableado en `src/sahelsst/analysis/screening.py`
> (puente `processed`→ciencia) + `scripts/04_screen_sst.py`. Cubo **18 sistemas × 3 cuencas × 3 leads
> = 162** combinaciones; gate **por cuenca** (no AND, D-13), 1000 surrogates. **Primario (detrend ON):
> 143/162 pasan** — PAC 18/18/18 (ACC del índice .90→.76), ATL 18/18/12 (.51→.24, barrera de
> primavera), MED 17/13/11 (.33→.05, marginal/persistencia); único fallo en lead 1 = `cmcc_s4` MED.
> **Suplemento (detrend OFF): 156/162** — los pases extra se concentran en ATL-L3 y MED-L2/3 (skill
> aliaseado por **baja frecuencia compartida modelo↔obs** —tendencia + decadal/AMV, no separables en
> 1993–2016—; PAC inmune) → **valida detrend ON como primario**
> (aísla el skill interanual de teleconexión, foco del paper). Skill escalar continuo `acc_index`/`msss_index`
> (índice de área cos-lat) emitido para el scatter de D-13. Salidas: `data/interim/screening/sst_screening{,_nodetrend}.csv`
> + `sst_masks{,_nodetrend}.nc` (FDR→F4). Diagnósticas en `figures/diagnostic/`. **Fleco abierto:** ubicación
> del análisis de sensibilidad (sin cambios).
>
> **2026-06-17 — D-16 REVISADA: filtrado y primario (tras revisar Suárez-Moreno et al. 2018, JClim).**
> El MATLAB MO2DAP y el paper de 2018 aíslan lo interanual con un **high-pass Butterworth (8-yr MO2DAP /
> 7-yr paper, `filtfilt`)**. **Se DESCARTA ese filtrado para este estudio** (no como suplemento, fuera) por
> tres razones, dominando la pregunta de **predecibilidad operativa de sistemas dinámicos**: (1) `filtfilt`
> es **acausal** (usa el futuro) → ningún forecast operativo puede realizarlo, así que medir skill sobre la
> serie filtrada mide algo irrealizable; (2) borra la **predecibilidad real** ligada a la componente
> decadal/tendencia que un modelo sí puede acertar; (3) sobre **24 años** un high-pass de 8-yr deja ~3 ciclos
> y hunde los DOF. El high-pass tenía sentido en el paper (1921–2010, 90 yr) porque la pregunta era
> diagnosticar el mecanismo/(no)estacionariedad interanual frente al fondo multidecadal — **pregunta distinta**.
> **Consecuencia (cambia el primario de D-16):** el detrend lineal es igualmente *in-sample*/acausal y
> también elimina predecibilidad por tendencia → **PRIMARIO = señal completa (sin filtrar, sin detrend)** en
> TODO (ACC D-10 y MCA), lectura única coherente para el scatter central. **Detrend lineal ON pasa a
> SUPLEMENTO de atribución** (cuánto del skill/teleconexión es interanual vs tendencia; D-10 ya lo dio:
> 156 señal completa vs 143 detrended). **Salvaguarda en el MCA:** diagnóstico de contaminación por tendencia
> — se correla `U`/`V` del modo líder con una rampa lineal; si el modo 1 sobre señal completa es esencialmente
> la tendencia en alguna cuenca, se reporta y para esa cuenca se usa el suplemento detrend. La validación
> física del cableado MCA (2026-06-17) reproduce la (no)estacionariedad del paper: tPAC y eMED en fase SC
> (significativa) en 1993–2016 → fuertes y con signo correcto (El Niño→Sahel seco; Med cálido→Sahel húmedo;
> `rUV` tPAC 0.54 = idéntico al paper); tATL en fase **NSC** (rota tras ~1990, Fig 2b) → modo líder débil
> (SCF 0.54), footprint no significativo y signo ambiguo = la teleconexión rota, no un error.
>
> **2026-06-17 — D-12 REFINADA: M1 de DOS FACETAS + dominios de regresión + huella system-specific.**
> Al cablear M1 sobre datos reales se constató que **sobre la caja Sahel el footprint es casi uniforme**
> (todo el Sahel se seca/humedece a la vez) → la **congruencia** (sin centrar) capta signo+amplitud de la
> RESPUESTA media, pero la **pattern-corr centrada ≈ 0** (no hay estructura espacial intra-caja que casar;
> verificado: pcorr@Sahel 0.03/0.07/−0.09 vs pcorr@ÁfrOcc 0.42/0.19/0.16). Por eso **M1 reporta dos facetas
> complementarias** (validado por el autor): `m1_response` = **congruencia @ SAHEL** (fidelidad de respuesta,
> PRIMARIA, pre-registrada, operativamente relevante) y `m1_structure` = **pattern-corr @ África Occidental**
> (fidelidad de la estructura espacial, p.ej. el dipolo Guinea–Sahel). Pesos `w = cos(lat)·|Rg_obs|` (máscara
> SUAVE, sin borde de caja ajustable); sensibilidad = peso por significación obs. Esto **no altera la
> pre-registración** (Sahel sigue siendo el dominio de la respuesta). **Convenio de regresión** (config
> `regression_domains`): U/V se calculan en la caja del MCA pero los mapas se regresan sobre un **dominio
> mayor** (caja MCA dotted): SST por cuenca (ENSO/Atlántico/Med, escala de color POR CUENCA para que MED no
> sea una mota), precip África Occidental. **Interpretación del scatter central (M3):** X = ACC (skill de
> SST), Y = `m1_response` (fidelidad). Si skill≡fidelidad caerían en una diagonal; **NO lo hacen** → skill de
> SST es **necesario pero no suficiente** (cuadrante "SST correcta, teleconexión equivocada": p.ej. eccc_s3/s5,
> meteo_france_s9, ncep_s2 en PAC). **Caveat:** donde el footprint obs no es significativo (tATL/NSC) la
> congruencia está **mal condicionada** → la dispersión ahí es ruido; lo cuantificará M4. Vista
> **system-specific** = matriz huella (sistemas × cuenca·lead, color=fidelidad, rayado=no pasa gate; embrión F7).
> Implementado en `analysis/metrics.py` + `scripts/06_metrics.py`. **Pendiente: M4** (bootstrap → barras de
> error + marcar fidelidad no evaluable donde obs no significativa).
>
> **2026-06-17 — M4 IMPLEMENTADA (bootstrap de años) + reordenación de facetas.** Bootstrap de AÑOS
> **uniforme obs↔sistema** (remuestreo emparejado de los 24 años, 1000 réplicas; `bootstrap_fidelity` en
> `analysis/mca_teleconnection.py`, `scripts/07_bootstrap.py`). Es la incertidumbre **consistente** (todas
> las celdas y ambos lados comparten 1993–2016). **Hallazgo que reordena D-12:** (1) el footprint OBSERVADO
> @Sahel apenas es significativo (FDR: PAC 0/240, ATL 0/240, MED 4/240) → el TARGET es ruidoso a n=24;
> (2) por eso `m1_response` (congruencia @Sahel) tiene **IC enormes** (ancho ~1.4 incluso en ENSO), mientras
> que `m1_structure` (pattern-corr @ÁfrOcc, ~1400 puntos) es **robusta** (IC ~0.5–0.7, acotada lejos de 0).
> **Decisión (A, validada):** el **scatter central usa `m1_structure` como Y primario** (robusto, con IC) y
> `m1_response` como **complemento honesto** (con su IC ancho a la vista); se mantiene "skill ≠ fidelidad"
> pero la fidelidad robusta es la **estructural**. **Flag de no-evaluable** anclado a la **robustez del modo
> observado** = SCF de obs < 0.70 (marca ATL: SCF_obs 0.56; PAC/MED ~0.88) — más defendible que la FDR
> del footprint (que, sobre el dominio grande, era demasiado estricta y marcaba todo). En el scatter de
> estructura emerge una **relación positiva** skill↔fidelidad (PAC arriba-dcha), con dispersión real.
> **MIEMBROS = limitación documentada:** D-16 solo persistió per-miembro los ÍNDICES clave (no los mapas),
> así que el bootstrap de miembros del *footprint* exigiría re-leer crudo y N varía (10–60) y obs no tiene
> miembros → el bootstrap de años (dominante, uniforme) es el primario; el complemento de spread de miembros
> a nivel de índice (opción 3) queda disponible pero no implementado.

> **2026-06-18 — PASO B: faceta MECANÍSTICA de M1 implementada.** Cierra el dictamen físico de la
> teleconexión por el lado de la CIRCULACIÓN (`analysis/mechanism.py`, `scripts/08_mechanism.py`).
> Por celda (sistema, cuenca, lead) se regresan los campos del sector pre-registrado
> (`config.teleconnection_metrics.mechanism_sectors`) sobre **U del modo 1** (opción A: cada fuente con su
> propio U; obs de circulación = **ERA5**, sistemas = su campo al lead) y se compara obs↔sistema con
> **congruencia ponderada** (signo+amplitud, primaria) y **corr de patrón** (estructura), con peso
> w=cos(lat)·|patrón_obs|. Campos derivados con **`windspharm`** (χ/ψ/viento divergente, armónicos esféricos)
> sobre el campo **global** y recortados al sector (windspharm devuelve lat N→S → `sortby('lat')`); flujo de
> humedad = producto u·q, v·q. Vectores → congruencia sobre las dos componentes concatenadas. **Robustez:**
> algunos sistemas enmascaran 850 hPa bajo superficie (p.ej. BoM ~11% NaN sobre terreno alto) → se compara
> solo en puntos finitos comunes obs∩sistema; `ncep_s2` carece de `q_850` → ATL/MED no evaluables (PAC
> sí) → **156/162 celdas**. Faro diagnóstico: `scripts/diag_mecanismo.py` (`--layout {grid,stacked}`).
> Salida: `data/interim/metrics/mechanism{,_detrend}.csv`.
>
> *(2026-06-18, refinamiento)* Sector PAC simetrizado a **30S–30N** (`[-180,180,-30,30]`, antes −20..30):
> χ₂₀₀ es planetario y el overturning de Walker es simétrico respecto al ecuador → se incluye su rama del
> HS. **Convención del faro de mecanismo: display == sector métrico** para las 3 cuencas (a diferencia de
> SST/precip, donde display ⊇ caja MCA con caja dashed, porque allí la caja MCA es la región del
> *predictor*; aquí el sector ES la región de diagnóstico, no hay nada que expandir → sin caja dashed).
> Efecto numérico nulo: PAC +0.93 → +0.938 (los modelos también reproducen la rama del HS).
>
> *(2026-06-18, decisión PRINCIPISTA — variables del mecanismo)* Debilidad detectada: las variables del
> mecanismo venían del draft sin criterio explícito (un revisor preguntaría "¿por qué estas y no otras?").
> **Decisión:** la MÉTRICA usa **UNA variable primaria por cuenca**, anclada al mecanismo físico establecido:
> **PAC = χ₂₀₀** (circulación divergente de altura = célula de **Walker**, teleconexión remota);
> **ATL = uvq₈₅₀** y **MED = uvq₈₅₀** (**transporte de humedad de capas bajas** hacia el Sahel — mismo
> diagnóstico para las dos cuencas de humedad). Se **descartan del titular**: `divwind200` (=∇χ, redundante
> con χ₂₀₀, no información nueva), `mslp` y `q850` (secundarias), `ψ₂₀₀` (parte rotacional, faceta distinta).
> Las secundarias quedan disponibles para **figuras** (escalar de fondo + quiver del vector, D-14), no para
> la métrica. Frase de defensa: *"ENSO actúa por la circulación divergente de altura (Walker); Atlántico y
> Mediterráneo por el transporte de humedad de capas bajas a 850 hPa."*
> **Números recomputados (más honestos y discriminantes):** mech_congruence mediana **PAC +0.97**
> [+0.72,+0.99] (Walker casi perfecto) ≫ **ATL +0.22** [−0.12,+0.56] (flujo monzónico apenas reproducido;
> el +0.51 anterior estaba inflado por mslp) > **MED −0.06** [−0.56,+0.53] (transporte mediterráneo **ni se
> reproduce**: mediana negativa). El gradiente Walker≫monzón>Med se agudiza. **Cadena causal pooled** (scatter
> `scripts/09_scatter_mechanism.py`): r(mecanismo,footprint)=+0.48, r(skill,footprint)=+0.44, r(skill,
> mecanismo)=+0.63; el argumento NO vive en el r pooled (mezcla cuencas) sino en el **contraste por cuenca**:
> MED tiene skill SST decente pero mecanismo ~0 → es el contraejemplo nítido de "skill ≠ fidelidad".
>
> *(2026-06-18, INCERTIDUMBRE del mecanismo)* M4 (`07_bootstrap.py`) cubría footprint/skill/rUV pero NO el
> mecanismo. Se añade `mechanism.bootstrap_mechanism` + `scripts/11_bootstrap_mechanism.py`: bootstrap de
> años uniforme obs↔sistema (300 réplicas; windspharm/derivados se calculan UNA vez, el bucle solo
> re-regresa sobre el U remuestreado) → IC95 de mech_congruence por celda + flag `crosses_zero`. **Resultado
> que blinda la tesis:** fracción de celdas con mecanismo **significativo** (IC95 no cruza 0) —
> **PAC 51/54** (señal completa) / 52/54 (detrend); **ATL 0/51 y MED 0/51** (señal completa), MED 2/51
> (detrend). Es decir: la teleconexión de humedad (Atlántico, Mediterráneo) **no la reproduce
> significativamente NINGÚN sistema** a n=24, mientras el Walker (PAC) es robusto en casi todos.
> Salida: `data/interim/metrics/mechanism_boot{,_detrend}.csv`. **Nota de rendimiento:** el bucle de SVD/
> regresión va con **BLAS de un solo hilo** (`OMP_NUM_THREADS=1`); en multihilo (y peor, dos procesos en
> paralelo) se sobre-suscriben los núcleos y se arrastra (de minutos a horas). PENDIENTE: mostrar el IC en
> las figuras (marcar en el fingerprint de F6 las celdas con IC que cruza 0).
>
> *(2026-06-18, estilo de figuras de síntesis)* Color del mecanismo en F6/F7 = **`Spectral_r`** (divergente
> SIN blanco: azul=−, verde-amarillo≈0, rojo=+ → todo coloreado, evita que ATL/MED ≈0 se "descoloren" como
> con RdBu_r); números del fingerprint en negro. **F7 aislado** = panel (b) (enlace causal mecanismo→footprint),
> `scripts/09_scatter_mechanism.py --layout causal` → `scatter_F7_causal.png`. Convención de tamaño global:
> marcador más grande = menos lag.
>
> **2026-06-22/24 — D-18, D-20 … D-23 documentadas (lote de implementación + figura de apoyo).**
> **D-18:** corregido el **bug del flujo de humedad no lineal** (`u'·q'`, solo el eddy de 2º orden,
> subestimaba ATL/MED) → `q·u`/`q·v` sobre el campo pleno y luego anomalía (`scripts/03b_moisture_flux.py`);
> la conclusión cualitativa (ATL/MED no reproducen la humedad) no cambia, pero los números honestos de
> uvq₈₅₀/mfc₈₅₀ salen de aquí y alimentan D-17/D-21/D-23. **D-20:** **combinación de los componentes
> ECCC/CanSIPS** (s4+s5=v3, s2+s3=v2) en un sistema operativo (lineales=media; flujo no lineal=campo pleno
> combinado desde crudo; idx por miembro=concatenación; `scripts/03c_eccc_combine.py`) → **cubo principal =
> 16 sistemas**, componentes sueltos al suplementario. **D-21:** **descomposición del moisture budget** de la
> firma local `−∇·(qV)′` en termodinámico + dinámico + transitorio (Held&Soden06/Seager10), con el estado
> medio en `scripts/03d_mean_state.py` y la figura `22_moisture_budget.py` (suplementario). **D-22:**
> consolidado el **lenguaje visual común** de las figuras de síntesis (F4/F6/F7/F8): marcador=cuenca,
> tamaño=lead, relleno+reborde gris=robusto/hueco=no, barras IC95, mecanismo `Spectral_r`. **D-23:** **F8 de
> apoyo** — added-variable plot que muestra que el **sesgo de estado medio (mfc_clim=−∇·(q̄V̄)) degrada la
> teleconexión MÁS ALLÁ del skill SST** (r parcial|ACC: PAC −0.60, ATL −0.69, MED −0.70; n=42/cuenca, leads
> 1–3); explica el "skill ≠ fidelidad" (MED) y ancla D-19. **Pendiente** (no bloquea): test de sensibilidad
> del gate σ-ratio/MSSS (D-19, suplementario).

Leyenda de impacto:
- 🟥 **alto** — puede cambiar resultados/figuras o afirmaciones del paper.
- 🟧 **medio** — mejora rigor/robustez; cambios numéricos menores.
- 🟩 **bajo** — limpieza/reproducibilidad; sin efecto científico.

---

## D-1 · Squared covariance fraction (SCF) mal definida — `MCA.m`  🟥

**MATLAB actual**
```matlab
diagD = diag(D);            % valores singulares σ_i
Dns   = diagD / sum(diagD); % σ_k / Σσ_i
Dn    = Dns(n);
```
El comentario lo llama *squared covariance fraction (scf)*, pero calcula la
**fracción de valor singular**, no la SCF.

**Problema.** La SCF canónica (Bretherton et al. 1992; Wallace et al. 1992) es
`SCF_k = σ_k² / Σ_i σ_i²`. La cantidad reportada (`σ_k / Σσ_i`) es distinta numéricamente
y está mal etiquetada. Además `C = Y*Z'` no se divide por `nt` (es matriz de scatter, no
de covarianza); esto no afecta a patrones ni a ratios, pero conviene fijarlo por claridad.

**Propuesta.** Calcular `scf = s**2 / np.sum(s**2)` y, opcionalmente, también la covarianza
cuadrada total (SC) y el ratio NC para tablas. Mantener `C = Y@Z.T / (nt-1)` para que los
valores singulares sean covarianzas interpretables.

**Impacto.** 🟥 **APROBADA — y confirmada contra el draft.** El manuscrito
(§ *Maximum covariance analysis*) **define la SCF correctamente**: "*proportion of the total
squared covariance*", con `SCF_k = λ_k / Σλ_i` donde `λ` es el **autovalor** del modo. Como
en la SVD `λ = σ²`, la definición del paper es `σ²/Σσ²` (la canónica). **`MCA.m` calculó
`σ/Σσ`, que NO coincide con la ecuación del propio paper.** Por tanto no es reetiquetado: el
port implementa la definición del paper (`s**2/sum(s**2)`) y **hay que recalcular los valores
de SCF**; los números que aparezcan en el draft / pie de Fig. 1 (si salieron de `MCA.m`)
deben actualizarse. Acción al implementar: localizar los valores SCF citados en el texto y
las figuras y regenerarlos.

---

## D-2 · Test de significancia de la regresión es un t-test pareado — `RGttest.m`  🟥

**MATLAB actual**
```matlab
Rg    = (U * var_seasonal) / nt;
sig_i = ttest(U, var_seasonal_i, 'Tail','both', 'alpha',alpha);  % t-test PAREADO
```

**Problema.** `ttest(a,b)` con dos vectores de igual longitud contrasta
`H0: media(U − x_i) = 0`. Eso **no** evalúa si la regresión/correlación en el punto `i`
es significativa: compara las medias de dos series, no la pendiente. Como `U` está
estandarizada y `x_i` es anomalía (media ≈ 0), el test acaba dependiendo sobre todo de
si `media(U) ≈ 0`, no de la fuerza de la relación espacial. Es estadísticamente incorrecto
para un mapa de regresión.

**Propuesta.** Significancia del coeficiente vía test sobre la correlación:
`t = r * sqrt((n−2)/(1−r²))`, `df = n−2`; **o** test de permutación (coherente con
`RgMontecarlo2.m`, que ya se usa en otra rama del código). Recomiendo **unificar todo en
permutación** (ver D-4) para tener un único criterio defendible en todo el paper.

**Impacto.** Cambia qué puntos aparecen como significativos (sombreado/puntitos) en las
figuras de regresión. 🟥

---

## D-3 · Significancia de *diferencias* vía `ttest2` sobre productos — `difRGttest1.m`, `difRGttest2.m`  🟥

**MATLAB actual**
```matlab
var1_i = U1 .* var_seasonal_i;
var2_i = U2 .* var_seasonal_i;
sig_i  = ttest2(var1_i, var2_i, 'Tail','both', 'alpha',alpha);
```

**Problema.** `ttest2` (dos muestras, varianzas independientes) contrasta si
`media(U1·x) = media(U2·x)`. Pero (a) ambas muestras comparten `x` y `U1,U2` están
correlacionadas → se viola la independencia, varianza mal estimada; (b) la media del
producto no es el coeficiente de regresión cuya diferencia se quiere testar. Es un proxy
frágil de "¿es significativa `Rg1 − Rg2`?".

**Propuesta.** Sustituir por el test de permutación de diferencias ya presente
(`difRgMontecarlo.m` → `RgMontecarlo.m`), que es el enfoque correcto. Es decir:
**deprecar `difRGttest1/2` en favor del Monte Carlo** y dejar un único método de
diferencias.

**Impacto.** Afecta a los mapas de *diferencia* de regresión (obs − modelo, lead1 − lead4…). 🟥

---

## D-4 · Monte Carlo: pocas permutaciones, sin semilla, no reproducible — `RgMontecarlo.m`, `RgMontecarlo2.m`  🟧

**MATLAB actual**
```matlab
np = 300;
... Nu = randperm(nt); ...        % RNG sin semilla
if abs(m(j)) < abs(sigM(j)); sig(j)=sig(j)+1; end
sig = sig/p*100;                  % percentil empírico (mayor = más significativo)
```

**Problema.**
1. **`np = 300`** da p-values inestables cerca del 95 % (resolución ~0.33 %). Estándar
   moderno: ≥ 1000 (mejor 5000–10000) — barato en NumPy vectorizado.
2. **RNG sin semilla** ⇒ resultados no reproducibles entre ejecuciones (crítico para un
   paper). Fijar `numpy.random.default_rng(seed)` desde `config.yaml`.
3. Se permutan **`u` y `c` independientemente**; permutar uno basta para romper el
   emparejamiento (el doble es redundante, no incorrecto).

**Propuesta.** Implementación vectorizada con semilla fija, `n_permutations` configurable
(default 1000), test de dos colas explícito. Conservar exactamente la lógica del
estadístico (diferencia de regresiones, |perm| < |obs|).

**Impacto.** Estabiliza y hace reproducibles los contornos de significancia. Cambios
numéricos pequeños respecto a una corrida concreta de MATLAB. 🟧

---

## D-5 · Convención de signo del modo MCA hecha a mano — `MCA.m` (+ scripts `set_U_signs`, `A1_2/A1_3`)  🟧

**MATLAB actual.** El signo de los vectores singulares de la SVD es arbitrario; en el
código original se corrige **manualmente** por modelo/región con scripts dedicados.

**Problema.** El ajuste manual de signos es propenso a error, no reproducible y difícil de
auditar para un revisor.

**Propuesta.** Convención de signo **determinista**: fijar el signo de modo que la
expansión `U` (o el patrón espacial sobre una caja de referencia, p. ej. SST del
Mediterráneo o precipitación del Sahel) tenga correlación positiva con un índice de
referencia. Documentar la regla. Elimina por completo el paso manual.

**Impacto.** Mismos patrones, signos consistentes y automáticos. 🟧 (Decisión: ¿qué
referencia usar para fijar el signo? — a acordar.)

---

## D-6 · Dos criterios de significancia coexisten (t-test vs Monte Carlo)  🟧

**Observación.** El código tiene dos vías paralelas: `RGttest`/`difRGttest*` (t-test) y
`RGvarsig`/`RgMontecarlo*`/`difRgMontecarlo` (permutación). Distintas figuras podrían
haberse generado con criterios distintos.

**Propuesta.** Unificar en **un único método de significancia** para todo el estudio
(recomendado: permutación, D-2+D-3+D-4), y opcionalmente añadir **control de tasa de
falsos descubrimientos / significancia de campo** (Wilks 2016, FDR) dado que un mapa
realiza miles de tests simultáneos. Esto último es una mejora moderna bien vista por
revisores.

**Impacto.** Coherencia metodológica en todo el paper; el FDR suele *reducir* el área
sombreada (más conservador, más defendible). 🟧

---

## D-7 · Filtro Butterworth interanual — `lowButter.m`  🟩

**MATLAB actual**
```matlab
[c12,d12] = butter(4, 2/cutoffper, 'low');   % cutoff = cutoffper años
% padding por reflexión (Mann 2004, "minimum slope") + filtfilt (zero-phase)
```

**Valoración.** Está **bien planteado**: 4º orden, `filtfilt` (fase cero) y padding por
reflexión en los bordes. Se traslada casi 1:1 a `scipy.signal.butter` + `filtfilt`.

**Propuesta.** Port fiel; exponer `order`, `cutoff_years` y `boundary` por `config.yaml`;
documentar que el "interanual" es `total − low-pass`. Verificar que el padding por
reflexión reproduce el de MATLAB (test unitario). 🟩

---

## D-8 · Enmascarado de NaN con bucle — `removeNaN2.m`  🟩

**MATLAB actual.** Bucle sobre `ns` para detectar columnas (puntos de malla) sin NaN.

**Propuesta.** Vectorizar: `valid = ~np.isnan(field).any(axis=0)`. Idéntico resultado,
trivial. Devolver máscara booleana + plantilla para reinsertar a malla completa. 🟩

---

## D-9 · I/O, estructura de datos y reproducibilidad (transversal)  🟧

**MATLAB actual.** ~300 ficheros `.mat` (24.6 GB), uno por modelo/variable/lead; metadatos
(lat/lon/tiempo/unidades) implícitos en el nombre del fichero y el orden de los arrays.

**Propuesta.**
- Migrar a **`xarray` + NetCDF** con coordenadas y unidades explícitas (CF-conventions).
  Campos en `(time, lat, lon)` con nombres y atributos, en vez de matrices `(nt, ns)` mudas.
- El array `(nt, ns)` que consumen las funciones core se obtiene como **vista** (stack
  `lat,lon → space`) justo antes del SVD; el remapeo a malla usa la máscara de D-8.
- Datos **regenerables desde la fuente** (scripts de descarga) → el repo no versiona datos;
  snapshot archivado en Zenodo al publicar.

**Impacto.** No cambia la ciencia; mejora enormemente la legibilidad, la robustez y la
reproducibilidad. 🟧

---

## D-10 · Robustez del método de selección de modelos por skill de SST  🟥  *(pendiente de dirección)*

**Método actual (draft, § "SST prediction skill", párr. 234-236).**
1. Hipótesis de trabajo: el skill de las teleconexiones forzadas por SST depende del skill de
   la propia SST predicha.
2. Por región oceánica (Pacífico trop., Atlántico trop., Mediterráneo): ACC punto-a-punto
   entre SST del hindcast (media de ensemble) y SST observada.
3. Se cuenta el nº de puntos con **ACC positivo significativo**.
4. **Fórmula de tamaño muestral de Cochran (1977)** → nº mínimo de puntos significativos para
   considerar la muestra "representativa" (umbral de extensión espacial).
5. Un sistema se **selecciona** si supera el umbral en **las tres regiones** a un lead dado.
   → Resultan **CMCC, DWD, ECMWF, UKMO, NorCPM** a lead 1.
6. Taylor diagrams (Fig. 2) para los sistemas seleccionados.

**Problemas de robustez.**
- **(P1) Uso de Cochran fuera de su dominio.** La fórmula de Cochran dimensiona el tamaño de
  *muestra* para estimar una proporción en un muestreo aleatorio. Los puntos de malla **no son
  independientes** (fuerte autocorrelación espacial): el "tamaño muestral" efectivo es mucho
  menor que el nº de puntos, así que el umbral derivado de Cochran está **sesgado** y es
  difícil de justificar ante un revisor.
- **(P2) Multiplicidad espacial / significancia de campo.** Contar puntos significativos sin
  corregir por test múltiple ni por correlación espacial **infla** el área aparentemente
  significativa (problema clásico; Livezey & Chen 1983; Wilks 2016). Conecta con D-6.
- **(P3) Bajos grados de libertad temporales.** n = 24 años (1993-2016); además el filtrado
  Butterworth de 8 años altera el espectro → los DOF efectivos para el test de ACC punto-a-punto
  son aún menores. El test de significancia del ACC debe tenerlo en cuenta.
- **(P4) Umbral binario frágil.** Pasa/no-pasa sobre un umbral duro: pequeños cambios pueden
  cambiar qué sistemas entran. Falta análisis de sensibilidad.

**Opciones de mejora (a elegir/combinar).**
- **A — Significancia de campo por Monte Carlo (recomendada).** Sustituir Cochran por un test
  de **significancia de campo** (Livezey & Chen 1983): con surrogates de **fases aleatorizadas
  (Ebisuzaki 1997)** — método que ya usas para series — se construye la distribución nula del
  *área fracción de puntos significativos* esperable por azar bajo autocorrelación espacial;
  una región "pasa" si el área significativa observada excede el percentil 95 de esa nula.
  Atiende P1, P2 y P3 a la vez y es coherente con el resto de la metodología.
- **B — Control de FDR (Wilks 2016).** Aplicar control de la *false discovery rate* a los
  p-valores del ACC punto-a-punto antes de contar. Sencillo, estándar, conservador; complementa
  o sustituye a A para los mapas de Fig. 1.
- **C — DOF efectivos.** Calcular el tamaño muestral efectivo (autocorrelación de lag-1) o usar
  el test de Ebisuzaki **también punto-a-punto** para la significancia del ACC. Atiende P3.
- **D — Análisis de sensibilidad / selección continua.** Mostrar que el conjunto seleccionado
  es **estable** ante: nivel de significancia (0.01/0.05/0.10), umbral de área, datos crudos
  vs filtrados, y métrica (ACC vs MSSS). Opcional: **ranking continuo** por un índice de skill
  combinado entre regiones que confirme el clúster seleccionado. Atiende P4 y refuerza el paper.

**Recomendación.** **A + C** como núcleo metodológico (reemplazan Cochran con una base
defendible), **B** para los mapas, y **D** como tabla/figura suplementaria de robustez. Hay
que verificar que el resultado (los 5 sistemas a lead 1) se mantiene; si cambia, es un
hallazgo en sí.

**Decisiones (2026-06-03 / 2026-06-04):**
1. ✅ **Reemplazar Cochran por significancia de campo Monte Carlo (A)** + DOF efectivos (C);
   FDR (B) en los mapas de Fig. 1. → **IMPLEMENTADO** (`analysis/sst_skill.py`,
   `core/surrogates.py`).
2. ✅ **Segunda métrica = MSSS con descomposición de Murphy (1988)** (2026-06-04). Motivo: el
   ACC solo ve la fase/timing; las Taylor diagrams ya muestran infraestimación de amplitud en el
   Mediterráneo. Sobre anomalías estandarizadas el RMSE es redundante con el ACC (`MSE≈2(1−r)`);
   el MSSS separa fase (`r²`), sesgo condicional (amplitud) y sesgo medio. **Diseño C-con-opción-B:**
   MSSS como diagnóstico junto a la puerta ACC; `msss_gate=True` lo convierte en puerta dura.
   → **IMPLEMENTADO**.
3. ⏳ Ubicación del análisis de sensibilidad (D): **decidir más adelante** (cuerpo vs
   suplementario), al ver los resultados.
4. ⏳ *(tarea de implementación, no decisión)* **localizar el script MATLAB** que hace el
   conteo + Cochran (probable: `processing_regression_data_MCA/proc_sst_data/` o un script de
   skill) para reproducir el punto de partida exacto. **Verificar** si los 5 sistemas a lead 1
   se mantienen con el nuevo criterio; si cambian, es un hallazgo. (Baselines Cochran ya en
   `config.yaml`: PAC=304, ATL=281, MED=145, SAHEL=162.)

---

## D-11 · Protocolo de inclusión de sistemas estacionales  🟩  *(CERRADO: pool, periodo y 2 decisiones resueltos)*

**Problema.** El borrador presenta los sistemas analizados como dados ("usamos CMCC, DWD, …"),
lo que expone al paper a la pregunta de revisor *"¿por qué estos sistemas y no otros?"* y al
riesgo de *cherry-picking*. Además, varios centros ofrecen **múltiples versiones de sistema** en
CDS, y un número de sistema distinto **no implica solo "más reciente"**: a menudo cambia el
modelo océano-atmósfera subyacente, la resolución, el DA o el tamaño de ensemble.

**Decisión (2026-06-04).** Hacer la inclusión **explícita, pre-especificada y reproducible**,
separando dos capas que antes estaban mezcladas:

1. **Elegibilidad (pool candidato) — criterios objetivos, ciegos a resultados.** Un sistema
   entra si y solo si: (a) ofrece las variables **core** (`requires_variables_core`: SST,
   precip, mslp, u, v) a resolución mensual — la **humedad específica es opcional**: si falta,
   el sistema entra y solo se omiten sus diagnósticos de humedad; (b) su reforecast **cubre
   1993–2016**; (c) tiene **ensemble**; (d) está en C3S/CDS (+ **NorCPM1**, sistema de
   investigación externo). Se criba **todo** el catálogo CDS, no una lista preseleccionada.
2. **Cribado por skill (output) — el gate de D-10.** Único filtro basado en resultados,
   legítimo porque deriva de una **hipótesis física a priori** (la fidelidad de la teleconexión
   exige fidelidad en la SST), aplicado uniformemente con significancia de campo + MSSS.

**Política de versiones.** **Dos versiones por centro: una operativa primaria + una de
sensibilidad** (snapshot CDS fechado; atributos en Tablas 1–2). El **centro es la unidad de
independencia**: el conteo y cualquier agregación son **por centro, no por versión** (las
versiones de un mismo centro comparten código/sesgos → no son miembros independientes; tratarlas
con igual peso sería pseudo-replicación, Knutti et al. 2017). La 2ª versión alimenta el
**análisis de sensibilidad por versión** (¿cambia la conclusión del centro entre sus versiones?).

**Anti-cherry-picking.** (i) Criterios de elegibilidad fijados **antes** de mirar teleconexiones;
(ii) el paso de skill de SST se aplica a **todo el pool** (Figs 1–2 con todos); (iii) se **reporta
el skill de teleconexión del pool completo** (incluidos los que no pasan el gate), de modo que el
efecto del cribado es visible y comprobable, no asumido.

**Artefactos de reproducibilidad.** Diagrama de flujo tipo **PRISMA** (N en CDS → −sin variables
→ −sin cobertura → pool → gate → analizados, cada exclusión con motivo) en el suplemento; snapshot
CDS fechado; Tablas 1–2 con atributos de cada sistema. En `config.yaml`: `forecast.pool`,
`forecast.excluded` (con motivo), `forecast.snapshot_date`, `forecast.selected` (output de D-10).

**Resolución (snapshot CDS 2026-06-04).** Pool en `config.yaml` (`forecast.pool`): **9 centros**,
primaria + sensibilidad por centro (16 sistemas C3S) + **NorCPM1** externo. Cambios respecto al
borrador, ambos por criterio objetivo:
- **NCEP (CFSv2) entra con carencia anotada:** no ofrece `specific_humidity` en niveles de presión
  → participa en skill SST, MCA y circulación; se omiten sus diagnósticos de humedad (transporte
  de humedad, regresiones de q). Sin 2ª versión (solo system 2).
- **BOM (ACCESS-S2) entra:** centro **nuevo** no presente en el borrador, elegible. Sin 2ª versión.
- Primarias: ecmwf 51, **ukmo 605**, meteo_france 9, dwd 22, cmcc 4, jma 4, **eccc (4+5)**, ncep 2, bom 2.
- Sensibilidad: ecmwf 5, ukmo 604, meteo_france 8, dwd 21, cmcc 35, jma 3.

**Correcciones tras verificar las descripciones de sistema (doc C3S de reforecast, 2026-06-04):**
- **UKMO:** la operativa vigente en el snapshot es **605 (GloSea6-GC5.1**, operativa desde mar-2026),
  no 604 (GC3.2, hasta feb-2026) → primaria 605, sensibilidad 604 (regla "operativa en el snapshot").
- **ECCC — CERRADO (2026-06-05):** cada CanSIPS son **dos componentes combinados**, no dos versiones.
  **Primaria = CanSIPSv3** (CanESM5.1 + GEM5.2-NEMO = `system` 4+5); **sensibilidad = CanSIPSv2**
  (CanCM4i + GEM-NEMO = `system` 2+3). CanSIPSv2 **entra por elegibilidad, no por juicio**: el browser
  verificó en el snapshot CDS (2026-06-05) que `system` 2 y 3 están **activos** (sin marca de retirado),
  cubren **1993–2016**, y exponen **todas las variables core** (SST/precip/mslp en single; u/v/q a
  200 y 850 hPa en pressure). Coherente con tratar 4+5 como una sola versión. Así ECCC tiene su gemelo
  de sensibilidad como el resto de centros, sin aplicar ningún criterio post-hoc.
- **NCEP:** el reforecast *dedicado* de CFSv2 es **1993–2010**; **2011–2016 son forecasts en tiempo
  real reutilizados** como pseudo-hindcast → caveat anotado (además de la carencia de humedad).
- Etiquetas/ensembles de hindcast corregidos (CMCC 4 = SPS4/CMCC-CM3, JMA 4 = CPS4, Météo 9 = 31
  miembros, etc.). UKMO sin enero-1993 en CDS (issue G4).

**Periodo de estudio — CONFIRMADO 1993–2016 (reforecast, no forecast).** El reforecast común está
**topado en 2016** por ecmwf, ukmo, cmcc35 y ncep (los demás llegan a 2020–2024, pero el común no
pasa de 2016 sin sacrificar a ECMWF/UKMO). Inicio común 1993 (solo ECMWF llega a 1981). **No se
incluyen** años de forecast en tiempo real (post-2016): otro producto, distinto ensemble/config →
cambio de régimen. El bajo nº de años (24) se mitiga con los **DOF efectivos** (D-10), no forzando
años heterogéneos.

**Descarga.** `product_type: monthly_mean` (**todos los miembros**, dim `number`). Corregido el
2026-06-05: aunque el formulario del CDS ofrece `ensemble_mean`, ese producto (MARS `type=em`)
devuelve `MarsNoDataError` para los datasets seasonal-monthly; solo `monthly_mean` trae datos
(verificado con una matriz de peticiones mínimas sobre system 5/51, variables tp/sst/t2m). La
**media de ensemble** que usa el paper/MCA se calcula promediando sobre `number` en el preprocesado
(D-9); de paso queda disponible el spread. Coste: el volumen crudo crece ~25× (p.ej. SEAS5.1 = 25
miembros), absorbido por el disco externo. Malla servida = 1°×1° (coincide con la del análisis).
`data_format: netcdf` con **gate de validación** (netcdf4 es Experimental en CDS → validar que un
fichero decodifica bien todas las dimensiones antes de la descarga masiva; fallback a grib+cfgrib).

**NCEP — CERRADO (2026-06-05): se mantiene 1993–2016 con caveat.** Restringir NCEP a 1993–2010 le
daría una muestra distinta a la del resto y confundiría *skill* con *periodo*; se conserva el rango
común con el caveat del pseudo-hindcast (2011–2016) documentado en `config.yaml` y aquí.

**ECCC — CERRADO (2026-06-05): CanSIPSv2 entra como sensibilidad** (verificada elegible en el
snapshot; ver nota de ECCC arriba). Con esto, **las dos decisiones de D-11 quedan resueltas** y el
pool está cerrado: 9 centros, todos con primaria + sensibilidad salvo NCEP y BOM (un solo sistema).

**Fleco no bloqueante.** Ubicación del análisis de sensibilidad por versión (junto al de D-10; cuerpo
vs material suplementario).

---

## D-12 · Comparación objetiva de teleconexiones + convención de proyección (opción A)  🟥  *(APROBADA 2026-06-15)*

**Método actual (borrador).** La comparación modelo-vs-obs de la teleconexión se hace por
**mapas de diferencia** (obs − modelo) con significancia (MC / t-test, ver D-2/D-3), sin un
**escalar de fidelidad de patrón** rankeable (no hay pattern-correlation ni congruencia ni
Taylor sobre los patrones MCA). Los escalares que sí calcula son **SCF** y **rUV** (= `corr(U,V)`,
fuerza del acoplamiento) del MCA propio, y por otra rama **ACC/RMSE** de skill de lluvia. La
convención de proyección es **mixta**: el footprint **SST/precip** se calcula imponiendo el EC
observado `U_obs` sobre los campos del modelo (`A2_proc_regression_dif_MCA.m`, l. 96/132), mientras
que los **mecanismos de circulación** usan el EC **propio** `U_sist` (árbol
`Us_sst_pcp_heter_regression/`, l. ~102). Las métricas se calculan solo sobre **media de ensemble**
y **sin CIs** sobre SCF/rUV/patrón.

**Problemas.**
- **(P1) Convención mixta = dos preguntas distintas mezcladas.** Imponer `U_obs` mide la *respuesta
  forzada sincronizada con la observación* (incluye skill de timing); usar `U_sist` mide el
  *mecanismo intrínseco* del modo propio del modelo. El borrador aplica la primera a SST/precip y la
  segunda a circulación → no se mide lo mismo en cada campo. El `U_obs` impuesto sobre SST/precip del
  modelo es, de hecho, una elección de "eje respuesta-forzada" **colada** en un análisis que en
  circulación es "eje proceso". El autor confirma que **fue un error no intencionado**; la intención
  siempre fue el camino de proceso (`U_sist`), como en los mecanismos.
- **(P2) Sin escalar de fidelidad de patrón** → la comparación de patrones queda **visual**, no
  rankeable ni con incertidumbre.
- **(P3) No existe el puente fidelidad↔predecibilidad** que promete el título: MCA y skill viven en
  ramas separadas, sin figura/número que los una.
- **(P4) Sin incertidumbre en los escalares** y solo media de ensemble (correlaciones de patrón
  infladas; sin distribución entre miembros).

**Decisión (2026-06-15).**
1. **Opción A unificada.** **Todo** el bloque de teleconexión (footprint SST, footprint precip,
   y mecanismos de circulación) se calcula con el coeficiente de expansión **propio** de cada caso:
   `U_obs` sobre variables observacionales/ERA5, `U_sist` sobre las variables del propio sistema.
   Se **elimina** el `U_obs` impuesto sobre campos de modelo (divergencia corregida respecto al
   borrador). Razón: separa limpiamente **proceso** (fidelidad de teleconexión) de **timing**
   (skill), que son los dos ejes del paper. Válido aun siendo hindcasts; además, como el cribado
   SST (D-10) ya selecciona sistemas con `U_sist ≈ U_obs`, en SST ambas convenciones casi coinciden
   (la diferencia se nota en precip y circulación). La ambigüedad de signo de `U_sist` se resuelve
   con la convención determinista de **D-5**.
2. **Cuatro métricas objetivas** (calculadas por celda `(cuenca, lead)`; ver cubo en D-13):
   - **(M1) Fidelidad de patrón** — **coeficiente de congruencia** (robusto al signo) como primaria
     + **correlación de patrón centrada** como secundaria, entre `Rg_obs(U_obs)` y `Rg_modelo(U_sist)`
     para cada campo, sobre **dominios fijados a priori** (results-blind). **Faro** para el
     scatter/mapa = **footprint de precip** (la teleconexión de lluvia); los campos de circulación
     (u/v/q/mslp) son **diagnóstico de mecanismo**, no entran en el escalar único.
   - **(M2) Fuerza de acoplamiento** — `rUV = corr(U_sist, V_sist)` (MCA propio) + **SCF**, frente a
     los valores de obs.
   - **(M3) Puente fidelidad↔skill** — **scatter** de M1 (fidelidad de precip) vs **ACC** de lluvia
     JAS (D-10), **resultado central** del paper; alimenta la figura de predecibilidad (D-13).
   - **(M4) Incertidumbre** — **bootstrap sobre años y sobre miembros** → CIs en cada escalar;
     reportar **media de ensemble vs distribución entre miembros**; en la estadística, **centro**
     (D-11) y **lead** (D-13) son **no-independientes** (no pooling ingenuo).

**Dominios y ponderación de las métricas (2026-06-15).** Sobre qué región se calcula cada métrica:
- **Footprint SST** → caja de la **cuenca predictora** (PAC/ATL/MED, las del MCA) + SST global
  como diagnóstico de cargas remotas espurias.
- **Footprint precip (faro M1)** → caja **SAHEL** (solo tierra, GPCC), caja dura.
- **Mecanismo / circulación** → el "puente" dinámico **no vive en una caja obvia y es distinto por
  cuenca** (igual que las variables): **sectores pre-registrados** por la vía física fuente→Sahel
  (PAC = pan-tropical para χ200/Walker; ATL = Atlántico trop.+África O.; MED = Med–Sáhara–Sahel; en
  `config.yaml: teleconnection_metrics.mechanism_sectors`). La métrica de patrón es **congruencia/
  pattern-corr ponderada por `|Rg_obs|`** (se mide donde la dinámica **observada** actúa → results-
  blind y sin borde de caja ajustable, evita dilución del lejano-campo), con **peso de área
  `cos(lat)`** y máscara mar/tierra. **Sensibilidad:** máscara de **significancia de campo observada**
  (opción ii). Esto evita el cherry-picking del borde y es coherente con M1 (la fidelidad se evalúa
  donde existe la teleconexión, no donde se puso una caja).

**Impacto.** 🟥 Define las figuras y los números cuantitativos de la 2ª parte; corrige una
convención del borrador (P1).

---

## D-13 · Diseño del análisis de teleconexión: per-cuenca + cubo de leads + figura síntesis  🟥  *(APROBADA 2026-06-15)*

**Método actual (borrador).** El cribado de SST exige que un sistema pase **las tres cuencas**
(PAC, ATL, MED) a un lead dado (AND global) → resultan ~5 sistemas; el análisis de teleconexión se
restringe a ese subconjunto y se centra en **lead 1** (aunque el skill se calcula a leads 1–4).

**Problemas.**
- **(P1) El AND global condiciona la muestra sobre el propio resultado.** La tesis central es
  "fidelidad → skill" (M3); filtrar antes por "pasa las 3 cuencas" **restringe el rango del
  predictor** (range restriction) → **atenúa/sesga** justo esa relación, y convierte una
  **hipótesis comprobable** en un **filtro impuesto** (petición de principio).
- **(P2) Confla tres teleconexiones físicamente distintas** (ENSO-Sahel, Atl-Sahel, Med-Sahel): un
  sistema bueno en MED y malo en PAC se descarta entero.
- **(P3) Mata el tamaño muestral** justo para la estadística objetiva de la 2ª parte (CIs, ranking).
- **(P4) Centrar en lead 1** desaprovecha el eje de predecibilidad.

**Decisión (2026-06-15).**
1. **Cribado per-cuenca, no AND global.** Para analizar la teleconexión de la cuenca *b* a un lead
   solo se exige que el sistema pase el gate de *b* a ese lead (gate mínimo: que exista el modo SST
   al que responder). Tres análisis paralelos por cuenca.
2. **Conjunto amplio para el scatter.** El resultado central M3 se reporta sobre el conjunto más
   amplio defendible (todos, o todos los que pasan el gate por-cuenca), para un test honesto sin
   restricción de rango. **Centro = unidad de independencia** (D-11) en los estadísticos.
3. **Eje lead = 1, 2, 3 con JAS COMPLETO** (revisado 2026-06-16; antes "1–4"). El análisis es un
   **cubo `sistemas × cuencas × leads`**; cada celda lleva un **MCA propio** (→ fidelidad M1/M2) y un
   **ACC** de lluvia JAS (→ skill). El **gate del cribado es per `(cuenca, lead)`**. El **lead es
   no-independiente** (autocorrelado dentro de un sistema) → tratarlo como tal (scatter por lead, o
   lead modelado; nunca pooling `sistema×lead` como puntos independientes). Interpretación física:
   **lead corto = memoria de SST inicializada** (persistencia); **lead largo = teleconexión generada
   por la dinámica del modelo** (test más exigente) → la **co-decadencia fidelidad/skill con el
   lead, por cuenca**, es el argumento mecanicista del paper.
   - **Por qué 1–3 y no 1–4 (verificado contra CDS, 2026-06-16):** C3S solo ofrece `leadtime_month`
     1–6 (=lag 0–5; el 7 devuelve **400 Bad Request**, no `MarsNoDataError`). Con `fM1 = mes de init`
     (mes válido = `start + fM − 1`), **JAS completo (Jul-Ago-Sep) solo se forma para inicios
     Abr/May/Jun** (leads 3/2/1); el inicio **Marzo (lead 4) no alcanza Septiembre** (necesitaría
     fM7). Re-descargar no resuelve (el fM7 no existe en C3S). Se elige **leads 1–3 full-JAS** (justo
     y consistente entre todos los sistemas) frente a un lead-4 incompleto/sesgado. El start de Marzo
     (ya descargado) queda como posible sensibilidad "JA a lead 4".
   - **NorCPM1** tiene 7 pasos (lag 0–6); se **alinea a C3S quedándose con lag 0–5**, con extracción
     de JAS por **mes válido verificado** (su calendario es `months since 1900`). Su lag 6 se descarta.
4. **Figura síntesis "mapa de predecibilidad" (`cuenca × sistema × lead`) — ABIERTA.** Se decide al
   ver resultados. Candidatas (evitar **3D literal**, mal visto en revisión): **(a) trayectorias en
   el plano fidelidad–skill** (cada sistema una polilínea sobre los leads; faro narrativo);
   **(b) heatmap con colormap bivariado** (color 2D = skill × fidelidad; resumen exhaustivo);
   **(c) huellas radiales** por sistema. Guardarraíles: escala de color común entre cuencas, orden
   de filas por centro, stippling de significancia (bootstrap, M4).

**Impacto.** 🟥 Cambia qué sistemas entran y sobre qué muestra se hacen las afirmaciones centrales;
multiplica el análisis por el eje lead.

---

## D-15 · Datasets observacionales de referencia (SST y precip)  🟧  *(APROBADA 2026-06-15)*

**Contexto.** Elección de la "verdad" observacional para el MCA, el cribado de SST (ACC) y la
verificación de lluvia. **No se exige convergencia con el MATLAB**; se elige por mérito para este
estudio (periodo 1993–2016, cuencas trop. Pacífico/Atlántico/Mediterráneo, lluvia del Sahel).

**Decisión.**
- **SST → OISST v2.1 (primario).** 0.25°, satelital: mejor resolución para el **Mediterráneo**
  (cuenca pequeña/costa compleja, donde HadISST 1° o ERSST 2° pierden detalle); 1993–2016 es plena
  era satelital. **Twin de SST opcional/diferido** (HadISST o ERSSTv5) para incertidumbre observacional.
- **Precip → GPCC Full Data Reconstruction (primario).** **Gauge puro** → árbitro
  **independiente** del skill (CHIRPS mezcla satélite IR + estaciones, es blended) y estándar en la
  literatura del Sahel; a 1°/mensual/interanual la alta resolución de CHIRPS (0.05°) se pierde al
  regriddear.
- **Twins de robustez — OPCIONALES y al mismo nivel para ambas variables** (incertidumbre
  observacional; se deciden al ver resultados, no entran en el pipeline por defecto):
  **ERSSTv5/HadISST** para SST y **CHIRPS** para precip. CHIRPS ataca el caveat real de **densidad
  decreciente de pluviómetros** en el Sahel (cubre 1981–presente, 50°S–50°N → todo 1993–2016): si
  el resultado se sostiene con un producto de naturaleza distinta, es una robustez potente. En
  `config.yaml: observations.*.robustness_optional`.

**Impacto.** 🟧 Mejora robustez/independencia del árbitro; no cambia el método.

---

## D-16 · Preprocesado (D-9) y convenciones de análisis  🟥  *(APROBADA 2026-06-16)*

**Contexto.** Cómo se pasa del crudo (C3S, ERA5, NorCPM1, OISST, GPCC) a los campos
analizables, y qué convenciones de anomalías/detrend/estandarización usa el análisis. Decidido en
discusión 2026-06-16 (independiente de lo hecho en MATLAB donde proceda).

**Arquitectura: adaptadores de fuente → modelo común → pipeline uniforme → `processed` NEUTRO.**
Toda la heterogeneidad (nombres, lon 0–360→−180..180, calendario, unidades, orientación, concat de
décadas GPCC, GRIB de NorCPM) vive en **adaptadores por fuente**; a partir de ahí, **un solo
pipeline** se aplica igual a todos. Los `processed` son **neutros**: media de ensemble, JAS,
anomalías con deriva corregida, unidades físicas, enmascarado, 1° (+ spread). El **detrend y la
estandarización de precip son transformaciones de la CAPA DE ANÁLISIS**, no se hornean en disco.

**Pipeline por campo:** media de ensemble (sobre `number` C3S / `ensemble0` NorCPM, +spread) →
extracción **JAS por mes válido**, leads 1–3 (D-13) → (derivar χ/ψ/flujo si aplica) → **anomalía
vs climatología PROPIA `(start, lead, punto)`** (corrige deriva del hindcast) → regrid a **1°**
(conservativo precip, bilineal resto, enmascarado) → *(capa de análisis: detrend, estandarización)*.

**Decisiones.**
1. **Anomalías (1a/1b).** Cada modelo vs su climatología propia `(start, lead)` (deriva); obs vs la
   suya. **Baseline común 1993–2016** (disponibilidad C3S; ERA5/OISST/GPCC igualadas por *match*).
   **Periodo completo** en MCA y ACC (sin leave-one-year-out, por simplicidad).
2. **Detrend (6b).** **Lineal, por punto, 1993–2016**, aplicado a **obs y a TODOS los sistemas,
   cada uno por su propia tendencia**, y a **TODAS las variables** (SST, precip, circulación,
   derivados) → el estudio entero vive en la **banda interanual** (coherente con el título;
   evita que el modo líder del MCA sea la tendencia coincidente en 24 años). **NO** Butterworth (el
   high-pass de 8 años es frágil en 24 años; D-7 queda implementado pero no se usa en el estudio).
   Es un **switch global de análisis** (`detrend on/off`): **primario = on**; **suplementario =
   estudio COMPLETO con detrend off** (MCA, homogéneas/heterogéneas, mecanismo, fidelidad, scatter,
   ACC y figuras) → cuantifica el aporte de la tendencia y prueba robustez.
3. **Estandarización (6a/6c).** Solo la **precip** se estandariza (**z-score por punto**), como
   predictando del MCA (→ matriz híbrida: SST en covarianza, precip en correlación; peso uniforme en
   el Sahel). El resto **no**. Los **coeficientes de expansión** se estandarizan (varianza unidad).
   **Mapas de regresión = regresar el EC sobre el campo TAL COMO entró**: precip → estandarizada
   (std/std), SST/circulación → físicas (**unidad/std**). Se **conserva la std de precip por punto**
   para reconstruir el footprint físico (mm·mes⁻¹/std) como **diagnóstico de amplitud** (suplemento).
4. **Regrid.** Malla común **1°** (360×180, lon −180..180). Conservativo para precip; bilineal para
   SST/vientos/mslp/q; regrid **enmascarado** en SST/precip (no contaminar costas).
5. **Derivados (windspharm).** χ/ψ/viento divergente sobre malla **global** 1° (armónicos esféricos);
   al ser **lineales conmutan** con el detrend. **Flujo de humedad `q·u` es no lineal** → se calcula
   sobre medias estacionales y luego pasa por anomalía→detrend como un campo más.
6. **Unidades.** SST→°C, precip→mm/mes (C3S `tprate` [m/s] requiere conversión), viento m/s, q kg/kg.
   (Las anomalías hacen las unidades casi irrelevantes para el MCA; se fijan por los mapas.)
7. **Persistencia.** `interim` (SSD): medias de ensemble estacionales JAS + spread. `processed`
   (SSD): anomalías físicas con deriva corregida + spread. **Per-miembro solo para los índices
   clave** (SST de cuenca, precip Sahel) para fiabilidad (M4). NorCPM1 alineado a lag 0–5 (D-13).
8. **Orquestación.** Empezar con **`scripts/03_preprocess.py`** config-driven y resumible
   (skip-existing), al estilo de los de descarga; Snakemake opcional si el DAG crece.

**Impacto.** 🟥 Define todas las entradas numéricas del análisis (modos, mapas, skill) y un
suplemento completo sin detrend.

---

## D-17 — Mecanismo de DOS FIRMAS (gran escala + local) y atribución a la humedad (2026-06-19)

Extiende el Paso B de D-12. Cada teleconexión se diagnostica con **dos firmas de circulación que
la bibliografía SST-Sahel estacional respalda** — **sin jerarquía** entre ellas. NO se usa el
lenguaje de "variable secundaria independiente": las firmas son las que son **por fidelidad a la
física documentada de cada teleconexión**, no por un argumento estadístico de ortogonalidad.

1. **Las dos firmas.** *Gran escala* (`mechanism_sectors`) = el **conducto** que comunica la SST
   hacia el Sahel. *Local* (`mechanism_sectors_local`) = la **respuesta sobre el Sahel/África
   Occidental**. Nombres: **"gran escala" / "local"** (en MED ambas son casi locales — su corredor
   trans-sahariano llega al Sahel —; se hace la nota en el texto, pero la distinción conducto↔respuesta
   se mantiene).

2. **Variables = el TIPO de mecanismo** (principio que resuelve la simetría ATL↔MED):
   - **PAC = dinámico** (Walker → subsidencia): χ₂₀₀ (gran escala) / **conv850 = −∇·v₈₅₀** (local,
     convergencia de masa). **Sin q**, y con razón (la vía ENSO→Sahel es subsidencia, no humedad).
   - **ATL = húmedo** (transporte): uvq₈₅₀ / **mfc850 = −∇·(q·v)₈₅₀** (convergencia de humedad).
   - **MED = húmedo** (Rowell 2003): uvq₈₅₀ / **mfc850**. Misma pareja que ATL → **q en las dos
     cuencas húmedas, nunca en PAC**.
   - conv850/mfc850 se calculan por **diferencias finitas** (divergencia esférica), NO con
     `windspharm`: a 850 hPa el nivel cae **bajo tierra** sobre los macizos saharianos (Aïr, Tibesti,
     Ahaggar) dentro del sector → la inversión global por armónicos no es viable; el operador local
     es además robusto a NaN. (χ₂₀₀ sí usa windspharm: 200 hPa nunca está bajo tierra.)
   - **Descartada MSLP para ATL local**: saturaba (~0.9 en todos los sistemas, campo suave de gran
     amplitud = baja sahariana) → fidelidad "fácil", no informativa.

   > **⚠️ CORRECCIÓN (2026-06-22).** La firma **local** se **unificó a `mfc850 = −∇·(qv)₈₅₀`**
   > (flujo de humedad propio, D-18) **en las TRES cuencas**, PAC incluido (no `conv850 = −∇·v₈₅₀`
   > como dice el guion de arriba). Motivo: endpoint **comparable** entre cuencas y **relevante para
   > lluvia** (P−E ~ convergencia de humedad). **PAC la PASA** (mediana local ≈ +0.33; el sesgo de
   > estado medio no la tumba) → la teleconexión se reproduce también en el endpoint húmedo local; el
   > carácter **dinámico** de PAC vive en su **gran escala** (χ₂₀₀ Walker, sin q). `conv850 = −∇·v₈₅₀`
   > (masa, sin q) queda como **robustez suplementaria**. Implementado en
   > `config.yaml: mechanism_sectors_local` (las tres = `mfc850`); alimenta los números de D-18/D-23.

3. **Dominios (caja `[lon_min,lon_max,lat_min,lat_max]`).**
   - Gran escala: PAC `[-180,180,-30,30]`; **ATL `[-40,30,-10,30]`** (oeste 60W→40W: el modo
     ecuatorial atlántico es del Atl ORIENTAL; 60W metía Caribe = ruido); **MED `[-10,35,12,40]`**
     (corredor de Rowell 2003 / Gaetani et al. 2011; **sin Golfo de Guinea**, que es territorio ATL).
   - **EN RECÁMARA**: caja MED vieja `[-20,45,5,47]` (contaminaba con Golfo de Guinea). Se reporta
     como **sensibilidad** si un revisor pregunta — el nulo de MED es **robusto al dominio**.
   - Local: PAC/ATL `[-20,30,0,30]` (dominio monzónico WAM); MED `[-10,25,12,25]` (Sahel
     norte-central + margen sahariano, donde converge la humedad exportada del Med). El ponderado
     por |Rg_obs| autolocaliza cada cuenca donde tiene señal.

4. **Métrica combinada = MEDIA** (titular), mínimo/large/local al suplementario. *El debate
   media-vs-mínimo se decidió con el bootstrap, no a priori.* El mínimo (conjunción "ambas firmas")
   parecía más honesto sobre el papel, pero el **bootstrap combinado** (punto 5) lo descarta: el
   mínimo lo tumba la firma que baje en cada réplica, y la **firma local (convergencia) es un residuo
   de pequeña escala intrínsecamente ruidoso a n=24** → el mínimo penaliza por **ruido de estimación**,
   no por fallo del modelo (PAC solo **5/54** robustas bajo mínimo). La **media** está anclada por la
   gran escala robusta y da el resultado defendible (PAC **51/54**). Matiz para el texto: la robustez
   de la media en PAC la sostiene la gran escala; la convergencia local es débil/ruidosa (panel propio
   + toggle). Punto estimado (mediana): media PAC +0.68 ≫ ATL +0.18 > MED −0.06.

5. **Bootstrap de años con remuestreo COMPARTIDO** (`bootstrap_mechanism_combined` + `scripts/14_`,
   n=300): por réplica remuestrea los años UNA vez y calcula ambas firmas sobre el mismo U → media y
   mínimo con su IC **propio** (no un proxy "alguna firma cruza 0"). Celdas robustas (IC no cruza 0):

   | | gran escala | local | **media** | mínimo |
   |---|---|---|---|---|
   | PAC | 51/54 | 9/54 | **51/54** | 5/54 |
   | ATL | 0/51 | 0/51 | **0/51** | 0/51 |
   | MED | 0/51 | 0/51 | **0/51** | 0/51 |

   Los cambios de dominio de ATL/MED **no rescatan** el nulo (robusto). En F6, las celdas robustas de
   la métrica titular se **resaltan con borde** (`--ic-mark border`).

   > **⚠️ CORRECCIÓN (2026-06-24).** Esta tabla y la línea de medianas del punto 4 (PAC +0.68 ≫
   > ATL +0.18 > MED −0.06) son **PRE-fix del flujo de humedad** (bug de D-18, corregido 06-22; este
   > ADR es del 06-19). El razonamiento media-vs-mínimo **sigue válido**, pero los números de **ATL/MED
   > cambian**: con el flujo corregido, **MED ya NO es nula** — mediana **+0.27** y **11/45 robustas**
   > (señal completa), concentradas en 4 centros europeos (DWD/ECMWF/CMCC/UKMO); y **refuerza en
   > detrend** (mediana **+0.43, 13/45**, n-boot=300, regenerado 06-24) → es **señal interanual**, no
   > tendencia. ATL sube en mediana (+0.38 full / +0.49 detrend) pero **0/45 robusto** en ambas (el
   > fallo genuino). PAC intacto (45/45). Tabla vigente y narrativa en **D-18** (corrección de impacto)
   > y **D-23**; el contraste central pasa a **ATL (fallo real) vs PAC/MED (reproducidas, MED en los
   > sistemas hábiles)**.

6. **Toggle de atribución dinámica vs humedad** (`scripts/13_toggle_moisture.py`, suplementario):
   para ATL y MED, sobre la caja de gran escala, congruencia de **uvq₈₅₀ (flujo, con q)** vs
   **uv₈₅₀ (viento, sin q)**. Resultado contundente — **el viento se reproduce y la humedad rompe la
   teleconexión**: ATL viento +0.66 → flujo+q +0.28 (Δq +0.38); MED viento +0.48 → flujo+q −0.20
   (Δq +0.68, la q invierte el signo). Confirma el skill de MSLP/balance: la **dinámica tiene skill;
   la termodinámica (humedad) es el eslabón que falla** en las dos cuencas húmedas.

   > **⚠️ CORRECCIÓN (2026-06-26).** Estos números del toggle son **PRE-fix del flujo (D-18)** y el
   > veredicto **se INVIERTE** con el flujo de campo pleno. Toggle vigente (`toggle_moisture.csv`,
   > post-fix 06-22): **ATL viento +0.58 → flujo+q +0.60 (Δq −0.01); MED viento +0.48 → flujo+q +0.32
   > (Δq +0.16, NO invierte el signo).** Meter la humedad ya **NO rompe** la teleconexión — el "q
   > invierte el signo" era **artefacto del bug `u'q'`** (subestimaba el flujo húmedo); con el campo
   > pleno la congruencia del flujo húmedo se recupera a ≈ la del viento. El fallo es **DINÁMICO, no
   > termodinámico**: la descomposición del sesgo de estado medio (D-23) muestra que el **término de
   > viento medio δV̄ domina** (ATL −0.72 vs termo +0.05; MED −0.66 vs −0.26). **Pendiente: regenerar
   > `toggle_moisture_detrend.csv` (06-19) y la figura S4 del toggle, ambos pre-fix.**

7. **Figuras.** Nueva **scatter de coherencia** (gran escala vs local, `scripts/12_`): PAC cierra
   ambas firmas; ATL/MED débiles/fallan con el mismo par de diagnósticos. F6/F7 (`scripts/10_,09_`)
   pasan a la **métrica combinada** (flag `--metric {combined,min,large,local}`; titular = `min`).
   Toggle (`scripts/13_`) = suplementario de atribución.

**Tabla de regiones (para el manuscrito):**

| Cuenca | MCA (SST) | Gran escala (var · dominio) | Local (var · dominio) | Tipo |
|---|---|---|---|---|
| **PAC** | `[-170,-80,-10,5]` | χ₂₀₀ · `[-180,180,-30,30]` | −∇·(qv)₈₅₀ · `[-20,30,0,30]` † | dinámico |
| **ATL** | `[-30,10,-20,5]` | uvq₈₅₀ · `[-40,30,-10,30]` | −∇·(qv)₈₅₀ · `[-20,30,0,30]` | húmedo |
| **MED** | `[-5,37,30,46]` | uvq₈₅₀ · `[-10,35,12,40]` | −∇·(qv)₈₅₀ · `[-10,25,12,25]` | húmedo |

(† local unificada a `mfc850 = −∇·(qv)₈₅₀` el 2026-06-22; `−∇·v₈₅₀` de masa = robustez suplementaria.
+ faro de precip SAHEL `[-15,15,10,18]`, común.) Refs de defensa: **Suárez-Moreno et al. 2018**
(paraguas, tres teleconexiones + no-estacionariedad); **Rowell 2003 / Gaetani et al. 2011** (MED);
**Mohino et al. 2011** (PAC); **Losada et al. 2010 / Rodríguez-Fonseca et al. 2011** (ATL).

**Impacto.** 🟥 Cierra el lado dinámico de M1 con un esquema principista y una atribución física
directa del fallo de predecibilidad a la humedad.

---

## D-18 — Bug del flujo de humedad no lineal (corrección 2026-06-22)  🟥

**Antes (bug).** El flujo de humedad lo construía `mechanism.build_field` como **producto de
anomalías** `u'·q'`. Pero el flujo es **no lineal**: `(uq)' ≈ ū·q' + q̄·u' + u'q'`. El producto de
anomalías retiene **solo el término eddy de 2º orden** `u'q'` y descarta los dos términos de
estado medio (`ū·q'`, `q̄·u'`), que son los dominantes → **subestima sistemáticamente la
teleconexión de humedad** de las cuencas húmedas (ATL/MED), justo donde se juega el argumento.

**Después (corregido).** `scripts/03b_moisture_flux.py` calcula `q·u` y `q·v` sobre el **campo
PLENO** (media JAS, media de ensemble en forecasts) y **luego** toma la anomalía con deriva
corregida + regrid. Persiste `processed/<ds>/<tag>_{qu,qv}_850_lead{L}.nc` (y ERA5), que
`mechanism` carga para `uvq850` y `mfc850`. Es el endpoint correcto para el balance de humedad
(P−E ~ convergencia de humedad).

**Impacto.** 🟥 Recalcula todas las firmas de humedad (uvq₈₅₀ gran escala y mfc₈₅₀ local) de ATL/MED
y PAC-local, y por tanto el toggle de atribución (D-17 pt6) y el sesgo de estado medio (D-23).
**El efecto fue MAYOR de lo estimado al corregirlo: cambia el veredicto de MED** (la nota previa "la
conclusión cualitativa no cambia" era incorrecta). Con el flujo completo (señal completa, post-fix
06-22) la congruencia combinada de MED pasa de mediana **−0.06 → +0.27** y de **0 → 11/45 celdas
robustamente positivas**, concentradas en **4 centros europeos** (DWD, ECMWF, CMCC, UKMO) a leads 1–3;
ATL sube en mediana (**+0.18 → +0.38**) pero **sigue 0/45 robusto** (CIs anchos, AEM observado no
estacionario, D-16); PAC estable (+0.68→+0.60, 45/45). **Confirmado en la rama detrend** (regenerada
2026-06-24, n-boot=300): MED **mejora** sin tendencia (mediana **+0.43, 13/45** robustas, núcleo
CMCC/DWD/ECMWF) → reproducción **interanual genuina**, no aliaseada por tendencia; PAC idéntico; ATL
nulo. **Veredicto corregido:** PAC robusto en todos; **MED reproducido por los sistemas hábiles
(señal interanual)**; **ATL = el fallo genuino**. Detectado al hacer el test de gate D-19 (2026-06-24).

---

## D-20 — Combinación de los componentes ECCC/CanSIPS (D-11, 2026-06-22)  🟧

**Contexto.** CanSIPS es por diseño la **combinación de 2 modelos**; el CDS los expone como sistemas
separados (`eccc_s4`+`eccc_s5` = CanSIPSv3; `eccc_s2`+`eccc_s3` = CanSIPSv2). El **producto
operativo es su mezcla**, no cada componente por separado → analizarlos sueltos sería irreal y
además pseudo-replicaría ECCC (dos "sistemas" del mismo centro).

**Decisión (implementada, `scripts/03c_eccc_combine.py`).** Construir el sistema combinado:
- **Campos lineales** (anomalías processed: sst, tp, msl, u/v 200/850, q850) = **media de los 2
  componentes** (la anomalía de la media = media de anomalías).
- **Flujo de humedad qu/qv** (no lineal, D-18) = flujo del **campo pleno COMBINADO**
  (`q̄_comb·ū_comb`), recomputado desde crudo (media de las medias de ensemble de los 2
  componentes) y luego anomalía+regrid — **no** la media de los flujos por componente.
- **Índices por miembro (M4)** = concatenación de los miembros de los 2 componentes.

Los componentes sueltos quedan **excluidos del cubo principal** (`analysis_exclude`) → reservados al
suplementario. **Cubo principal = 16 sistemas** con ECCC representado por CanSIPSv3 (primaria) /
CanSIPSv2 (sensibilidad), coherente con la política de versiones de D-11.

**Impacto.** 🟧 Hace entrar a ECCC en el cubo como producto operativo real; sin efecto sobre el resto
de centros.

---

## D-21 — Descomposición del moisture budget de la fidelidad local (3 términos)  🟧

**Motivación.** La firma **local** de las cuencas húmedas es `mfc850 = −∇·(qV)′`. Saber *qué término*
sostiene o rompe esa fidelidad (¿la humedad, el viento, los transitorios?) refuerza la atribución del
fallo. Descomposición de **Held & Soden 2006 / Seager 2010**:

> `−∇·(qV)′ = −∇·(V̄·δq)` [**termodinámico**] `− ∇·(q̄·δV)` [**dinámico**] `− ∇·(δV·δq)` [**transitorio/eddy**]

**Implementación.** Requiere el **estado medio climatológico** `V̄=(ū,v̄)` y `q̄`, que el preprocesado
**no persistió** (solo anomalías) → `scripts/03d_mean_state.py` los calcula (campo pleno JAS → media
de ensemble en forecasts → climatología baseline → regrid 1°; ECCC combinado = media de componentes;
solo sistemas con q850, NCEP fuera del budget). La figura `scripts/22_moisture_budget.py` regresa cada
término sobre `U(modo 1)` y mide congruencia obs↔sistema por cuenca/sistema → **4 paneles** (total + 3
términos). PAC se incluye (su firma local también es mfc₈₅₀).

**Impacto.** 🟧 Diagnóstico de atribución (complementa el toggle uvq↔uv de D-17 pt6); **suplementario**.

---

## D-22 — Lenguaje visual común de las figuras de síntesis (F4/F6/F7/F8)  🟩

**Decisión (estilo, consolidado 2026-06-18 → 2026-06-24).** Una **gramática visual única** en todas
las figuras escalares de síntesis, para que se lean entre sí sin releer la leyenda:

- **Marcador = cuenca:** PAC `o`, ATL `s`, MED `^` (`BMK`).
- **Tamaño = lead** (convención global **más grande = menos lag**): `LSZ = {1:130, 2:80, 3:45}` en
  F7/F8; `{1:85, 2:45, 3:22}` en el Taylor F4.
- **Relleno vs hueco = robustez:** **relleno con reborde gris** (`edgecolor "0.25"`, lw 0.8) = robusto
  (IC95 del mecanismo ∌ 0 / pasa el gate ACC); **hueco** (`facecolor none`, borde = color de cuenca,
  lw ~2) = no robusto / no pasa.
- **Barras 95% CI** = segmentos finos (`alpha ~0.22`, color = cuenca); en F8 propagadas al espacio de
  residuos.
- **Color del mecanismo = `Spectral_r`** (divergente SIN blanco: ATL/MED ≈0 no se "descoloran");
  números del fingerprint en negro. Gate por **borde/rayado** (`hatch.linewidth 0.35`).

**Impacto.** 🟩 Coherencia/lectura; sin efecto científico.

---

## D-23 — F8 (apoyo): el sesgo de estado medio degrada la teleconexión más allá del skill SST  🟥

**Tesis.** La cadena obvia es `ACC_SST → fidelidad`. La pregunta de apoyo: ¿el **sesgo de estado
medio** aporta poder explicativo **adicional** tras controlar por el skill SST? Es la pieza que
**explica el "skill ≠ fidelidad"** (en especial MED: pasa el gate ACC pero falla el mecanismo) y la
contraparte de D-19 (por qué no se endurece el gate por amplitud).

**Método (`scripts/24_meanstate_bias.py` → `25_fig8_meanstate_bias.py`).** Por sistema×cuenca×lead
(1–3): sesgo área-pesado (RMSE vs ERA5) de `q̄₈₅₀`, `|V̄₈₅₀|` y **`mfc_clim = −∇·(q̄V̄)`** sobre la
caja **local** de la cuenca; se cruza con ACC_SST, fidelidad de mecanismo (combinada) y de footprint
(`m1_structure`), con sus IC bootstrap y el flag de robustez. **Added-variable plot** (regresión
parcial) por cuenca: `x` = residuo del sesgo tras regresar ACC, `y` = residuo de la fidelidad tras
regresar ACC → la pendiente/`r` parcial = aporte del sesgo **controlando** por el skill SST.

**Resultado.** La **convergencia climatológica del flujo de humedad (mfc)** es la variable estrella;
`q̄` y `|V̄|` son más débiles → suplementario. **r parcial | ACC (mfc · mecanismo):** PAC **−0.60**,
ATL **−0.69**, MED **−0.70**; pooled −0.47 (n=42/cuenca, leads 1–3). Signo negativo consistente:
**a más sesgo de estado medio en la convergencia de humedad, peor la fidelidad de la teleconexión,
más allá del skill SST.**

**Descomposición del sesgo (suplementario, `scripts/26_fig8supp_budget.py`).** El sesgo de mfc_clim se
parte EXACTAMENTE (bilinealidad de q̄V̄; Held&Soden06/Seager10, **análogo de estado medio** del budget
de anomalía de D-21) en `−∇·(V̄_obs·δq̄)` [termo] + `−∇·(q̄_obs·δV̄)` [dinámico] + `−∇·(δV̄·δq̄)`
[transitorio] (`scripts/24_` emite `b_mfc_thermo/dyn/trans` + chequeo de cierre: residual 3·10⁻⁷;
transitorio mediano 16% de δmfc). Matriz **cuenca × término** de added-variable plots. **Hallazgo: el
término DINÁMICO (sesgo de viento medio δV̄) domina**, el termodinámico (δq̄) es plano — r parcial|ACC
(mech): ATL **dinám −0.72** vs termo +0.05; MED **dinám −0.66** vs termo −0.26; PAC ambos fuertes
(−0.59/−0.55). Lectura: **el sesgo de la circulación media estropea el entorno de convergencia** y
rompe la teleconexión (ATL/MED). **Coherente con el toggle de D-17 corregido** (2026-06-26): post-fix
D-18 la humedad **ya no rompe** la anomalía (ATL Δq −0.01, MED +0.16), de modo que **ambos análisis
apuntan a la dinámica (viento)** — ya no hay tensión que reconciliar (el caption no necesita disclaimer
de "respuesta vs climatología"; si acaso, se refuerzan).

**Alcance.** F8 del **manuscrito principal = `mfc · mecanismo`** (una fila, titular nítido); la matriz
de descomposición del budget y las variantes (`q`/`wind` × `mech`/`fp` + endpoint lluvia) son
**suplementarias** (las segundas borradas a propósito de `figures/diagnostic/`, regenerables; nota en
el docstring de `25_`).

**Impacto.** 🟥 Aporta el mecanismo físico del "skill sin fidelidad" y ancla la defensa de D-19
(la amplitud/estado medio es el eslabón, no el criterio del gate); la descomposición señala al
**sesgo de viento medio** como término dominante.

---

## D-24 — Amplitud, calibración y paradoja señal-ruido (RPC): la amplitud no es criterio de gate  🟥

**Contexto.** El debate del gate (D-19) y el σ-ratio bajo de MED en el Taylor (F4) dejaban abierta la
pregunta: ¿debería la **amplitud** (σ-ratio / MSSS) entrar en el gate? Se contesta con dos análisis
nuevos (2026-06-24): **(27)** sensibilidad del gate y **(28)** descomposición amplitud↔calibración.

**Análisis.**
- **`scripts/27_gate_sensitivity.py`** — re-aplica tres gates: `G_ACC` (actual), `G_σ` (ACC ∧ σ-ratio
  ∈ [0.5,1.5]), `G_MSSS` (ACC ∧ MSSS>0). Endurecer por amplitud **encoge N** (ATL pierde la mitad con
  MSSS; MED un 36% con σ) **pero el veredicto por cuenca es invariante** (mecanismo robusto: PAC ~100%,
  ATL 0%, MED ~21–30% en los tres gates) → el resultado **no lo sostiene** el gate ACC-solo.
- **`scripts/28_rpc_amplitude.py`** — Ratio of Predictable Components (Eade et al. 2014; Scaife &
  Smith 2018) desde los índices POR MIEMBRO de SST de cuenca: `RPC = ACC / (σ_em/σ_mem)` (>1
  underconfident, <1 overconfident), con IC bootstrap de años. Y la **penalización de amplitud en
  MSSS** = `(R−a)²` (a=σ-ratio, R=ACC; MSSS=2aR−a², óptimo en a=R → R²).

**Hallazgos (señal completa, IC95 de la mediana de cuenca con remuestreo de años compartido).**

| cuenca | σ-ratio | RPC [IC95] | penaliz. MSSS (R−a)² | lectura |
|---|---|---|---|---|
| **PAC** | 1.17 | 0.93 [0.74,0.99] | 0.087 | calibrada, amplitud plena |
| **ATL** | 0.95 | **0.60 [0.23,0.86]** | **0.268** | **overconfident robusto**: amplitud OK, señal que no verifica |
| **MED** | **0.53** | 1.01 [0.55,1.34] | **0.011** | RPC≈1, **amplitud baja pero MSSS en el techo** |

- **MED: el "problema de amplitud" es cosmético.** Su MSSS (0.352) ya está en el techo R² (0.353);
  como a≈R, la penalización es **0.011** (≈0). El σ-ratio 0.53 asusta en el Taylor pero **no cuesta
  skill**, y RPC≈1 dice que está calibrado → meter σ-ratio en el gate expulsaría MED **sin
  fundamento**. La teleconexión es real (mecanismo reproducido post-fix, D-18) solo amortiguada.
- **ATL: la mayor penalización (0.268) pero es OVERCONFIDENCE** (a≫R; RPC robusto <1) y aun calibrado
  el techo es bajísimo (R²=0.20, apenas bate climatología) → su fallo es de **fidelidad**, no de
  amplitud, y **no es recuperable por calibración** (por eso se descarta el ejercicio MOS).
- **PAC: calibrada y con amplitud plena.**

**Conclusión (cierra D-19).** Amplitud y skill son **ortogonales** donde importa: MED lo prueba
(σ-ratio bajo, skill intacto, calibrable); donde la amplitud sí penaliza (ATL) es por sobreconfianza
sin fidelidad, no recuperable. → **El gate = ACC-sola queda plenamente justificado y NO es circular.**
El **MOS se descarta** (MED no tiene margen que recuperar; ATL no se rescata).

**Figuras.** **Cuerpo: nueva F5** (tras el Taylor F4) = `fig_rpc_amplitude.png` (σ-ratio ↔ RPC, tres
regímenes; script 28). Las F5–F8 actuales **pasan a F6–F9**. **Suplementario = TABLA** (no figura;
decisión 2026-06-24; S7→S16→**Table S1** el 06-30 al pasar las tablas a secuencia propia):
sensibilidad del gate (`scripts/27_` → `docs/table_S1_gate_sensitivity.md`). Caveats: n=24 → RPC ruidoso (IC anchos, MED no es
"robustamente underconfident", solo calibrado); el sesgo de ensemble finito hace el RPC **conservador**.

**Impacto.** 🟥 Reencuadra el contraste entre cuencas (**ATL = fallo de fidelidad; MED = amplitud
calibrable; PAC = todo en su sitio**), cierra D-19 con evidencia y conecta el paper con la paradoja
señal-ruido. Implementado 2026-06-24.

**Nota — mecanismo robusto bajo gate marginal (gate ⊥ mecanismo).** En F6/F7 (señal completa) hay
**2 celdas MED con esquina (mecanismo robusto) y hatching (no pasan gate): dwd_s21 L1 y L3**. No es
contradicción: las dos marcas son **tests ortogonales**. El gate es **significancia de campo** del
footprint SST→lluvia (`field_pvalue ≤ 0.05`, fracción de área significativa vía Monte Carlo) — **no**
es el ACC del índice (por eso dwd_s21 L3, ACC 0.499, *falla* mientras dwd_s22 L3, ACC 0.486, *pasa*:
decide el p-valor de campo, no la magnitud del ACC). La esquina es el bootstrap de **congruencia del
puente** (gran escala + humedad). Una celda puede tener el puente reproducible y robusto mientras la
significancia de campo del footprint completo se queda **marginalmente** corta. Los dos casos son
**fallos por milésimas**: dwd_s21 **L1 field-p = 0.052** (+0.49 [+0.14,…]) y **L3 = 0.056** (+0.50
[+0.06,…]); el **mismo sistema pasa holgado en L2** (field-p = 0.008). Lectura: **refuerza MED** —
incluso en celdas que rozan el gate por abajo el mecanismo está robustamente presente; el límite es la
significancia de campo, no el mecanismo. (El gate define la **población de los recuentos** "reproduce
el mecanismo" y ancla el contraste de ATL "skill *con* footprint pero *sin* mecanismo", pero **no
condiciona el cálculo del bootstrap de mecanismo**, que se computa para todas las celdas — por eso la
esquina es visible sobre la celda rayada.)

---

## D-25 — Cierre del lazo predictor–mecanismo–respuesta: la fidelidad gobierna la skill de lluvia  🟥

**Contexto.** El paper medía skill del **predictor** (ACC del índice SST, D-10), fidelidad del
**mecanismo** (D-12/D-17) y de la **respuesta espacial** (footprint), pero **nunca la skill temporal de
la PRECIPITACIÓN del Sahel** como tal. El título promete "prediction skill of seasonal rainfall" y el
vínculo fidelidad→skill de lluvia estaba **argumentado, no medido**. D-25 cierra el lazo con un cálculo
que conecta la fidelidad ya existente (D-17) con la predicción intrínseca de lluvia — la **consecuencia**
del fallo de fidelidad (D-23 da la **causa**: sesgo de viento medio).

**Definición (PRIMARIA = a2, proyección estricta Opción-A).** Por celda `(sistema, cuenca, lead)`:
se proyecta la precip estandarizada del sistema sobre el **footprint OBSERVADO** (`Rg_obs` = precip-obs
regresada sobre `U_obs`), restringido a la caja Sahel `[-15,15,10,18]` y ponderado `cos(lat)`, → serie
de respuesta `S`; `acc_a2 = corr_t(S, V_obs)` sobre los 24 años, con `V_obs` = coef. de expansión de
precip del modo-1 (GPCC). Condiciona la skill al **patrón observado**, no al modo propio de cada
sistema (pre-empta la objeción "cada sistema predice SU propia variabilidad"). La referencia es
irrelevante: `corr(acc_a2[vs V_obs], acc_a2[vs O_obs]) = 1.000` (MAE 0.000), con `O_obs` = precip obs
proyectada sobre su propio footprint. Misma maquinaria que el MCA/fidelidad (`_cell_fields`,
`_uv_mode1`, *common mask* obs∩sistema, `in_sahel`). **ROBUSTEZ "(a) own-mode"** = `corr_t(V_sys,
V_obs)` desde la MCA propia de cada sistema → misma dirección. **Ni el ACC-SST ni la fidelidad se
redefinen.**

**Puente (análogo a D-23).** Correlación **parcial fidelidad ↔ `acc_a2` controlando por ACC-SST**
(fidelidad = media large+local, `acc_index` = control), por cuenca y pooled; **pooled-within**
(demeaned por cuenca) descarta Simpson. **Incertidumbre — eje justificado:** el estimando es una
correlación **entre celdas** y los 3 leads de un sistema no son independientes → IC95 por
**cluster-bootstrap sobre SISTEMAS** (remuestreo los 15/14 sistemas, celdas juntas; n=1000, seed 0). El
bootstrap de años (M4, D-12) da el IC de **una** celda — eje equivocado para una correlación cross-cell.

**Hallazgos (señal completa = primario, D-16). r parcial fidelidad↔acc_a2 | ACC-SST:**

| cuenca | n | r parcial | IC95 | p |
|---|---|---|---|---|
| **PAC** | 45 | **+0.78** | [+0.47, +0.92] | <1e-4 |
| **ATL** | 45 | **+0.35** | [+0.07, +0.59] | 0.019 |
| **MED** | 45 | **+0.42** | [+0.11, +0.60] | 0.005 |
| **POOLED** | 135 | **+0.44** | [+0.27, +0.57] | <1e-4 |
| pooled-within | 135 | +0.37 | [+0.14, +0.54] | <1e-4 |

- **Resultado fuerte — el predictor solo no basta.** Contribuciones únicas (added-variable): bajo a2
  la cuota única del predictor **colapsa** — pooled **`sst|fid` = +0.00 [−0.14, +0.18]** (IC cruza 0) —
  mientras **`fid|sst` = +0.44 [+0.27, +0.57]** es robustamente positiva en las tres cuencas. *Un
  predictor SST con skill no compra prácticamente nada de skill de lluvia si el mecanismo no se
  reproduce.* (Bajo own-mode el predictor SÍ leakea — pooled `sst|fid` +0.49 [+0.35, +0.61] — justo el
  leakage que a2 elimina al proyectar sobre el patrón observado; sin inversión de signo.)
- **Denominadores (cuadran con D-11/D-20):** `acc_a2` existe para **48/cuenca** (los 16 sistemas; solo
  precip → CFSv2 y NorCPM1 dentro); la correlación fidelidad↔skill sobre **45/cuenca** (CFSv2/`ncep_s2`
  fuera — sin q → sin fidelidad; NorCPM1 dentro); **42/cuenca** quitando NorCPM1 (= sample de D-23). El
  own-mode ATL de CFSv2 es **negativo** (−0.27/−0.35/−0.07).
- **Detrend (dato, NO interpretado — la interpretación va a Discussion):** en señal completa (primario)
  el lazo es fuerte en las tres cuencas (IC95 ∌ 0). Bajo **detrend** lo **sostiene PAC** (+0.72 [+0.42,
  +0.88]); **MED colapsa** (+0.09, p=0.57, IC cruza 0) y **ATL es marginal** (+0.29, p=0.075); el
  pooled cluster-CI cruza 0 — parte de la señal de las cuencas húmedas es de baja frecuencia.
- **Ancla narrativa:** apoyar en **PAC (fiel→skill, +0.78)** y en el **colapso de `sst|fid`**, NO en el
  ranking de medias ATL-vs-MED (la fidelidad media ATL +0.41 es el mismo conjunto **0/45 robusto** de
  D-17 → ruido). Contraste limpio: el mecanismo fiel de PAC convierte el predictor en lluvia; el roto
  de ATL no, ni con un predictor SST decente.

**Implementación.** `scripts/29_rain_skill_a2.py` (determinista, seed 0) → `data/interim/metrics/
{acc_a2,acc_a2_detrend,a2_skill_link}.csv`. Reusa la maquinaria de `mca_teleconnection`; no reinventa
prep. **Resultado de CIERRE → Results 3.7.** **Figura propia F9** (Ruta C, decidida 2026-06-29;
`scripts/30_fig9_rain_skill.py`, sin número embebido, 600 DPI): 2 paneles — (a) scatter
fidelidad→skill de lluvia ACC(Z) con r parciales+IC95; (b) barras `fid|sst` vs `sst|fid` con IC95
(colapso del predictor). Es el espejo-consecuencia de F7 (mean-state = causa). Cascada C aplicada a
las figuras: `fig5→F4, fig6→F5, fig7→F6, fig8→F7, fig4→F8`, nueva F9; cuerpo = **9 figs + Tabla 1 =
10** display items. Notación del eje = **Z** (coef. de expansión de respuesta; V en la literatura, Z
aquí para no chocar con el viento V).

---

## Resumen para aprobar

| ID  | Tema | Impacto | Recomendación | Estado |
|-----|------|---------|---------------|--------|
| D-1 | SCF mal definida | 🟥 | Corregir a σ²/Σσ² (= def. del paper) | ✅ implementada (`mca.py`) |
| D-2 | Sig. regresión = t-test pareado | 🟥 | Sustituir por permutación / test de r | ✅ implementada (`regression.py`) |
| D-3 | Sig. diferencias = ttest2 sobre productos | 🟥 | Deprecar → Monte Carlo de diferencias | ✅ implementada (`regression_diff`) |
| D-4 | Monte Carlo: 300 perms, sin semilla | 🟧 | ≥1000 perms, semilla fija, vectorizado | ✅ implementada (`montecarlo_significance`) |
| D-5 | Signo del modo a mano | 🟧 | Convención determinista | ✅ implementada (`mca.py`, `sign_reference`) |
| D-6 | Dos criterios de sig. coexisten | 🟧 | Unificar (+ opción FDR de campo) | ✅ implementada (`stats.benjamini_hochberg`, flag `fdr`) |
| D-7 | Butterworth | 🟩 | Port fiel, parametrizado | ✅ implementada (`filtering.py`) |
| D-8 | NaN con bucle | 🟩 | Vectorizar | ✅ implementada (`masking.py`) |
| D-9 | I/O `.mat` → xarray/NetCDF | 🟧 | Migrar con metadatos CF | ⏳ aprobada (se materializa en preprocesado) |
| D-10 | Selección de modelos por skill SST (Cochran) | 🟥 | Sig. de campo Monte Carlo (A) + DOF efectivos (C) + FDR (B) como **puerta ACC**; **MSSS/Murphy** como 2ª métrica (opción C, con interruptor a puerta dura B); sensibilidad (D) | ✅ **EJECUTADA** (2026-06-17) sobre datos reales (`analysis/screening.py` + `scripts/04_screen_sst.py`): cubo 18×3×3. **PRIMARIO = señal completa: 156/162** pasan (D-16 rev. 2026-06-17); detrend ON = suplemento de atribución (143/162). ⏳ ubic. sensibilidad |
| D-11 | Inclusión de sistemas estacionales (¿por qué estos?) | 🟩 | Pool por **elegibilidad** ciega a resultados; **2 versiones/centro** (primaria+sensibilidad, conteo por centro; ECCC=2 componentes/versión); NCEP entra sin humedad, BOM nuevo entra; periodo = reforecast común **1993–2016** (no forecast); no esconder fallos; flujo PRISMA + snapshot fechado | ✅ **CERRADO** (snapshot 2026-06-04/05): pool + periodo + NCEP (1993–2016+caveat) + ECCC (CanSIPSv2 sensibilidad, elegible) |
| D-12 | Comparación objetiva de teleconexiones + convención de proyección | 🟥 | **Opción A unificada** (`U_sist` propio en todo el bloque; se corrige el `U_obs` impuesto sobre modelos); 4 métricas: congruencia/pattern-corr de patrón (faro = precip), rUV+SCF, scatter fidelidad↔ACC (central), bootstrap años+miembros con centro/lead no-independientes. **REFINADA 2026-06-17:** M1 de **dos facetas** (`m1_response`=congruencia@Sahel primaria; `m1_structure`=pattern-corr@ÁfrOcc); regresión sobre dominio mayor (config `regression_domains`); huella system-specific. **M4 (2026-06-17):** bootstrap de años uniforme; `m1_structure`@ÁfrOcc = fidelidad primaria robusta (`m1_response`@Sahel complementaria, IC anchos a n=24); flag no-evaluable por SCF_obs<0.70 (ATL); miembros = limitación documentada. **PASO B (2026-06-18):** faceta **mecanística** de M1 (circulación regresada sobre U, obs=ERA5, congruencia+pcorr en sectores pre-registrados, χ/flujo de humedad vía `windspharm`). **Variable PRIMARIA única por cuenca** (principista 2026-06-18): PAC χ₂₀₀ (Walker), ATL/MED uvq₈₅₀ (transporte humedad); gradiente PAC +0.97 ≫ ATL +0.22 > MED −0.06 (skill≠fidelidad, MED el contraejemplo) | ✅ **APROBADA** (2026-06-15) · **M1–M4 + M1-mecanismo IMPLEMENTADAS** (2026-06-17/18, `metrics.py`+`mca_teleconnection.py`+`mechanism.py`+`scripts/06_,07_,08_`) |
| D-13 | Diseño análisis teleconexión: per-cuenca + cubo de leads + figura | 🟥 | Cribado **per-cuenca** (no AND); **conjunto amplio** para el scatter; **cubo sistemas × cuencas × leads (1–3, JAS completo)** — C3S solo da leadtime 1–6 → lead-4/Marzo no alcanza Sep (verificado 2026-06-16); gate per `(cuenca,lead)`, lead no-independiente; NorCPM1 alineado a lag 0–5; figura "mapa de predecibilidad" **abierta** | ✅ **APROBADA** (2026-06-15; leads revisados 2026-06-16) · ⏳ implementar |
| D-14 | Plan de figuras (manuscrito + suplementario) | 🟧 | Manuscrito **destilado** (7 figs: regiones, obs benchmark, mecanismo obs por cuenca a–c, cribado, footprint precip, **trayectorias faro F6**, **heatmap bivariado F7**) + suplementario = **cubo completo** + robustez. Mecanismo de sistemas = escalar en manuscrito, mapas en supp. Ver `docs/figure_plan.md` | ✅ **APROBADA** (2026-06-15) · F6/F7 abiertas |
| D-15 | Datasets observacionales de referencia | 🟧 | Primarios: SST = **OISST v2.1** (mejor para el Med), precip = **GPCC** (gauge puro, árbitro independiente). Twins de robustez **opcionales y al mismo nivel**: ERSSTv5/HadISST (SST) y CHIRPS (precip). No convergencia con MATLAB | ✅ **APROBADA** (2026-06-15) · ✅ primarios descargados |
| D-16 | Preprocesado (D-9) y convenciones de análisis | 🟥 | Adaptadores→pipeline uniforme→`processed` **neutro** (anomalías físicas con deriva corregida `(start,lead)`+spread, 1°). **REVISADO 2026-06-17 (predecibilidad operativa):** high-pass Butterworth **DESCARTADO** (`filtfilt` acausal → irrealizable operativamente; borra predecibilidad por tendencia; agresivo en 24 yr). **PRIMARIO = señal completa (sin filtrar, sin detrend)** en ACC y MCA; **detrend lineal ON = suplemento de atribución**; salvaguarda de contaminación por tendencia en el MCA. Precip estandarizada (z-score/punto); EC unit-variance; regresión sobre campo-como-entra. Baseline 1993–2016. Regrid conservativo precip/bilineal resto | ✅ **APROBADA** (2026-06-16) · **REVISADA** (2026-06-17) · ⏳ implementar |
| D-19 | Criterio del gate de SST: ¿solo ACC, o también amplitud (σ-ratio/MSSS)? | 🟧 | **Gate = ACC (fase del forzamiento)**, se mantiene. Razones: (i) la ACC mide la **predictibilidad del forzamiento** (lo no-corregible); la **amplitud (σ-ratio) es calibrable** (MOS/escalado); (ii) la **fidelidad de la teleconexión se mide con coeficientes de expansión U,V normalizados → insensible a amplitud por construcción**, luego meter σ-ratio en el gate sería incoherente con la métrica aguas abajo; (iii) endurecer el gate por amplitud **expulsaría a MED y borraría el contraste central** (MED pasa ACC pero falla el mecanismo → "skill sin mecanismo", explicado por el sesgo de estado medio, F8): sería **circular**. El **σ-ratio bajo de MED es diagnóstico, no criterio** → se reporta en texto; la *predictive skill* de lluvia (amplitud real) penaliza y es **resultado a reportar**, no filtro. Sensibilidad: re-correr con gate alternativo (σ-ratio∈[0.5,1.5] o MSSS>umbral) y mostrar que la fidelidad **no cambia** → **suplementario** | ✅ **DECIDIDA** (2026-06-24) · ✅ **test de sensibilidad HECHO** (`scripts/27_`, Table S1): veredicto por cuenca **invariante al gate** (PAC ~100%/ATL 0%/MED ~21–30% robusto en ACC, ACC+σ, ACC+MSSS). Reforzada por D-24 (amplitud ortogonal al skill) |
| D-20 | Combinación de los componentes ECCC/CanSIPS | 🟧 | CanSIPS = mezcla de 2 modelos que el CDS expone sueltos (s4+s5=v3, s2+s3=v2); el producto operativo es la combinación. **Lineales** = media de componentes; **flujo de humedad** (no lineal) = campo pleno **combinado** recomputado desde crudo; **idx por miembro** = concatenación. Componentes sueltos → `analysis_exclude` (suplementario). Cubo principal = **16 sistemas** (`scripts/03c_eccc_combine.py`) | ✅ **IMPLEMENTADO** (2026-06-22) |
| D-21 | Descomposición del moisture budget de la fidelidad local (3 términos) | 🟧 | `−∇·(qV)′ = −∇·(V̄·δq)` [termo] `− ∇·(q̄·δV)` [dinámico] `− ∇·(δV·δq)` [transitorio] (Held&Soden06/Seager10). Necesita el estado medio `V̄,q̄` (no persistido) → `scripts/03d_mean_state.py`; figura `22_moisture_budget.py` (4 paneles, congruencia obs↔sistema por término). Atribución de qué término sostiene/rompe la convergencia local → **suplementario** | ✅ **IMPLEMENTADO** (2026-06-22) |
| D-22 | Lenguaje visual común de las figuras de síntesis (F4/F6/F7/F8) | 🟩 | Gramática única: **marcador=cuenca** (o/s/^); **tamaño=lead** (+ grande = − lag, `LSZ`); **relleno+reborde gris=robusto / hueco=no** (IC95 ∌ 0 / pasa gate); **barras 95% CI** finas (color cuenca); **mecanismo=`Spectral_r`** (sin blanco), números en negro; gate por borde/rayado | ✅ **CONSOLIDADO** (2026-06-18 → 06-24) |
| D-23 | F8 (apoyo): el sesgo de estado medio degrada la teleconexión más allá del skill SST | 🟥 | Added-variable plot por cuenca: sesgo de estado medio (`q̄`, `|V̄|`, **`mfc_clim=−∇·(q̄V̄)`**) residualizado vs ACC frente a la fidelidad residualizada vs ACC. **mfc** = variable estrella (q̄/wind → supp). **r parcial \| ACC (mfc·mecanismo): PAC −0.60, ATL −0.69, MED −0.70**, pooled −0.47 (n=42/cuenca, leads 1–3). Explica el "skill ≠ fidelidad" (MED) y ancla D-19. **Descomposición del sesgo** (Held&Soden06, análogo estado medio de D-21; matriz cuenca×término, `scripts/26_`): el término **DINÁMICO (δV̄) domina** (ATL −0.72 vs termo +0.05; MED −0.66 vs −0.26), cierre exacto, transitorio ~16%; no contradice el toggle de D-17 (anomalía vs estado medio). F8 principal = `mfc·mecanismo` (1 fila); descomposición+variantes = supp (`scripts/24_,25_,26_`) | ✅ **IMPLEMENTADO** (2026-06-24) |
| D-24 | Amplitud, calibración y paradoja señal-ruido (RPC): la amplitud no es criterio de gate | 🟥 | Gate sensitivity (`scripts/27_`): veredicto por cuenca **invariante** a ACC/ACC+σ/ACC+MSSS. RPC (Eade14/Scaife&Smith18, `scripts/28_`, índices por miembro): **ATL overconfident robusto** (RPC 0.60 [0.23,0.86], σ-ratio OK → fallo de fidelidad, no de amplitud); **MED RPC≈1, σ-ratio 0.53 pero MSSS en el techo** (penaliz. (R−a)²=0.011 → amplitud cosmética/calibrable); **PAC calibrada**. Cierra D-19 (amplitud ortogonal al skill, gate ACC-solo justificado, NO circular). **MOS descartado** (MED sin margen, ATL no recuperable). **Cuerpo: nueva F5** (tras Taylor; F5–F8→F6–F9); gate-sensitivity → Table S1 (tabla, renum. 06-30) | ✅ **IMPLEMENTADO** (2026-06-24) |
| D-25 | Cierre predictor–mecanismo–respuesta: la fidelidad gobierna la skill de lluvia | 🟥 | Se medía skill del predictor (ACC SST), fidelidad del mecanismo y de la respuesta espacial, pero **nunca la skill temporal de la lluvia** del Sahel. **Definición primaria a2** (proyección estricta Opción-A): precip del sistema proyectada sobre el **footprint OBSERVADO** (Sahel `[-15,15,10,18]`, cos-lat), `acc_a2=corr_t(S,V_obs)`; referencia irrelevante (`corr(vs V_obs, vs O_obs)=1.000`). Robustez (a) own-mode `corr_t(V_sys,V_obs)`, misma dirección. **Puente** = r parcial fidelidad↔acc_a2 \| ACC-SST (análogo a D-23); IC95 por **cluster-bootstrap sobre sistemas** (n=1000, seed 0). **r parcial (señal completa): PAC +0.78 [0.47,0.92], ATL +0.35 [0.07,0.59], MED +0.42 [0.11,0.60], pooled +0.44 [0.27,0.57]** (IC95 ∌ 0 las tres). **Resultado fuerte:** la cuota única del predictor colapsa (`sst\|fid` pooled +0.00 [−0.14,0.18]) vs `fid\|sst` +0.44 [0.27,0.57] → *predictor con skill no compra lluvia sin mecanismo fiel*. Denominadores 48/45/42 (CFSv2 fuera sin q; NorCPM1 dentro). Detrend: lo sostiene PAC; MED colapsa, ATL marginal, pooled CI cruza 0 (dato, no interpretado). **Results 3.7**; **figura propia F9** (Ruta C, 2026-06-29; cascada `fig5→F4…fig4→F8`, nueva F9; cuerpo 9 figs + Tabla 1 = 10) | ✅ **IMPLEMENTADO** (2026-06-29; análisis `scripts/29_rain_skill_a2.py`, figura `scripts/30_fig9_rain_skill.py`) |
| D-17 | Mecanismo de DOS firmas (gran escala + local) y atribución a la humedad | 🟥 | Dos firmas por cuenca respaldadas por bibliografía, **sin jerarquía**; la variable matcha el TIPO: **PAC dinámico** (χ₂₀₀ gran escala sin q; local −∇·(qv)₈₅₀, unif. 2026-06-22); **ATL/MED húmedos** (uvq₈₅₀ / −∇·(qv)₈₅₀, q en ambas). conv850/mfc850 por diferencias finitas (850 cae bajo tierra → no windspharm). Dominios: ATL gran escala −40W (AEM oriental), MED `[-10,35,12,40]` (Rowell/Gaetani; vieja `[-20,45,5,47]` en recámara=sensibilidad). **Métrica combinada = MEDIA titular** (decidido por bootstrap combinado: el mínimo lo tumba la firma local ruidosa, PAC 5/54 vs media 51/54 robustas); mín/large/local al suplementario, borde=robusta. **Toggle uvq850↔uv850** (corregido post-D-18, 2026-06-26): meter q **NO rompe** (ATL Δq −0.01, MED +0.16); el fallo es **DINÁMICO** (sesgo de viento medio δV̄, D-23), no termodinámico. Scatter de coherencia (gran escala vs local) | ✅ **APROBADA** (2026-06-19) · **IMPLEMENTADA** (`config`, `mechanism.py`, `scripts/08_–14_`) |
| D-18 | Bug del flujo de humedad no lineal | 🟥 | El flujo `(uq)'` se calculaba como producto de anomalías `u'·q'` (solo el eddy de 2º orden) → **subestimaba** la teleconexión de humedad ATL/MED. **Corregido:** `q·u`/`q·v` sobre el **campo pleno** y luego anomalía+deriva+regrid (`scripts/03b_moisture_flux.py`). Conclusión cualitativa intacta; números honestos de uvq₈₅₀/mfc₈₅₀ salen de aquí | ✅ **CORREGIDO** (2026-06-22) · alimenta D-17/D-21/D-23 |

**Cómo proceder.** D-1 … D-10 con criterio **decidido** (2026-06-03). Implementación lista para
empezar: el core (`src/sahelsst/core/`) con tests contra referencias MATLAB —documentando las
divergencias deliberadas (D-1, D-2, D-3, D-4, D-6)— y después el módulo de selección de modelos
según D-10 (significancia de campo Monte Carlo). Único fleco abierto: dónde ubicar el análisis
de sensibilidad (no bloquea).
