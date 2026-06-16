"""Preprocesado (D-9 / D-16): adaptadores de fuente + pipeline uniforme.

Flujo: `adapters` normaliza cada fuente cruda (C3S, ERA5, NorCPM1, OISST, GPCC) al
modelo común (`model`); `pipeline` aplica las etapas uniformes hasta los `processed`
NEUTROS (media de ensemble, JAS por lead, anomalías con deriva corregida, regrid 1°).
El **detrend** y la **estandarización de precip** se aplican en la CAPA DE ANÁLISIS.

ESTADO: esqueleto (2026-06-16). Las etapas deterministas están implementadas; las que
dependen del env `sahelsst` (regrid xesmf, derivados windspharm) y las convenciones a
verificar contra datos reales (calendario NorCPM, conversión de unidades) están marcadas
con `TODO`/`NotImplementedError` para completarse y testearse con el env creado.
"""
