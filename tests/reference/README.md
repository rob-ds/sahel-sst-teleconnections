# Referencias MATLAB para validación

Aquí van **salidas pequeñas exportadas de MATLAB** (`.mat`/`.csv`/`.npz`) que sirven de
*baseline* para los tests del core: p. ej. los coeficientes de expansión `U`/`V` de un caso
conocido, un mapa de regresión y su máscara de significancia.

Uso previsto en los tests:
- Donde el port es **fiel** (D-7, D-8): comparar con `numpy.allclose`.
- Donde hay **divergencia metodológica deliberada** (D-1, D-2, D-3, D-4, D-6): no se exige
  igualdad numérica; se documenta la diferencia y se testea la *propiedad* esperada
  (p. ej. SCF en [0,1] y suma de SCF = 1; idempotencia de signos; estabilidad del p-value).

Estos ficheros de referencia son **pequeños** (kB) y sí pueden versionarse, a diferencia de
los datos crudos. Mantenerlos por debajo del límite de `check-added-large-files`.
