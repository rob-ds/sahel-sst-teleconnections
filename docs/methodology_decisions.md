# Registro de decisiones metodológicas (ADR)

> **Objetivo:** mismo enfoque científico que el código MATLAB original, pero mejorando
> la metodología donde esté justificado. Cada divergencia respecto a MATLAB se registra
> aquí con su antes/después y su razón, para alimentar la sección *Methods* del artículo
> y las respuestas a revisores.
>
> **Estado de cada decisión:** `propuesta` → `aprobada` → `implementada`.
> Esta es la **entrega (A): auditoría del core** sobre las 10 funciones de
> `MCA_sst_pcp_SAHEL_JAS/MCA_sst_pcp/MCA_functions/`. Nada está implementado todavía;
> a la espera de revisión y aprobación.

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

**Impacto.** Si en el paper se reportó "SCF" usando la fórmula vieja, el número cambia.
👉 **A confirmar contra el texto/figuras actuales** antes de fijar.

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

## Resumen para aprobar

| ID  | Tema | Impacto | Recomendación |
|-----|------|---------|---------------|
| D-1 | SCF mal definida | 🟥 | Corregir a σ²/Σσ² — **confirmar vs paper** |
| D-2 | Sig. regresión = t-test pareado | 🟥 | Sustituir por permutación / test de r |
| D-3 | Sig. diferencias = ttest2 sobre productos | 🟥 | Deprecar → Monte Carlo de diferencias |
| D-4 | Monte Carlo: 300 perms, sin semilla | 🟧 | ≥1000 perms, semilla fija, vectorizado |
| D-5 | Signo del modo a mano | 🟧 | Convención determinista |
| D-6 | Dos criterios de sig. coexisten | 🟧 | Unificar (+ opción FDR de campo) |
| D-7 | Butterworth | 🟩 | Port fiel, parametrizado |
| D-8 | NaN con bucle | 🟩 | Vectorizar |
| D-9 | I/O `.mat` → xarray/NetCDF | 🟧 | Migrar con metadatos CF |

**Cómo proceder:** revisa la tabla y marca cada D-x como *aprobada* / *modificar* /
*rechazada*. Las 🟥 (D-1, D-2, D-3) son las que conviene cerrar primero porque pueden
afectar a las afirmaciones del artículo. En cuanto estén aprobadas, implemento el core
(`src/medsahel/core/`) con tests que comparen contra referencias exportadas de MATLAB
(como *baseline*, documentando las divergencias deliberadas).
