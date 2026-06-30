**Tabla 1.** Sistemas de predicción estacional, versiones **primarias (operativas)** (reforecast común 1993–2016, estación JAS). La segunda versión por centro (análisis de sensibilidad, D-11) está en la **Tabla S2**. Todos se analizan sobre la ventana común 1993–2016 (24 años, verificado en el cubo); *Periodo* = disponibilidad nativa cuando excede esa ventana. † = dato pendiente de verificar contra literatura.

| Centro — sistema | Periodo | Inicialización | Ensemble (hindcast) | Atmósfera (modelo — resolución) | Océano (modelo — resolución) | Referencia |
|---|---|---|---|---|---|---|
| ECMWF — SEAS5.1 | 1981–2016 | 1 de cada mes | 25 | IFS Cy43r1 — TCO319 (~36 km), 91 niveles | NEMO v3.4 — ORCA 0.25°, 75 niveles | Johnson et al. (2019) |
| UKMO — GloSea6-GC5.1 | 1993–2016 | 1, 9, 17, 25 de cada mes | 28 (7/inicio) | UM GA7.2 — N216 (~60 km), 85 niveles | NEMO v3.6 GO6 — ORCA 0.25°, 75 niveles | Williams et al. (2017) |
| Météo-France — System 9 | 1993–2018 | último y penúltimo jueves del mes previo | 31† (config; confluence: 15 hindcast) | ARPEGE 6.5 — TL359 (~0.5°), 137 niveles | NEMO 4.2 — ORCA 0.25°, 75 niveles | Batté et al. (2021) |
| DWD — GCFS2.2 | 1993–2016† (C3S confluence: hasta 2023) | 1 de cada mes | 30 | ECHAM6.3 — T127 (~100 km), 95 niveles | MPIOM — TP04 0.4°, 40 niveles | Fröhlich et al. (2021) |
| CMCC — SPS4 (CMCC-CM3) | 1993–2016† (confluence: hasta 2022) | 1 de cada mes | 30 | CAM — ~0.5°, 83 niveles | NEMO v3.6 — ORCA 0.25°, 75 niveles | Gualdi et al. (2020) |
| JMA — CPS4 | 1993–2016† (confluence: hasta 2020) | 2 inicios desfasados 15 días | 10 (5/inicio) | JMA-GSM — TL319 (~55 km), 128 niveles | MRI.COM — tripolar 0.25°, 60 niveles | Yonehara et al. (2020) |
| ECCC — CanSIPSv3 (CanESM5.1 + GEM5.2-NEMO) | 1980–2023 | último y 5º-último día del mes previo | 20 + 20 (combinados) | CanESM5.1: T63 (~2.8°), 49 niv / GEM5.2: ~1.1°, 85 niv | ORCA 1°, 45 / 50 niveles | Lin et al. (2020) |
| NCEP — CFSv2 | 1993–2016 | cada 5 días, 4/día | 24 (4/inicio) | NCEP GFS — T126 (~1°), 64 niveles | GFDL MOM4 — 0.25–0.5°, 40 niveles | Saha et al. (2014) |
| BoM — ACCESS-S2 | 1993–2018 | 1 + 10 últimos días del mes previo | 27 | UM GA7.2 — N216 (~60 km), 85 niveles | NEMO v3.6 GO6 — ORCA 0.25°, 75 niveles | Wedd et al. (2022) |
| NorCPM1 (BCCR) — NorCPM1 (i2) | ~1985–2016 | 1 de cada mes | ~30 | CAM4-Oslo — 1.9°×2.5°, 26 niveles | BLOM — 1°, 53 niveles | Bethke et al. (2021) |

Notas:
- *UKMO GloSea6-GC5.1*: EXCLUIDO (no forma JAS a leads 1–3); UKMO se analiza con GC3.2 (Tabla S2)
- *ECCC CanSIPSv3 (CanESM5.1 + GEM5.2-NEMO)*: 2 componentes combinados (D-11)
- *NCEP CFSv2*: sin q850 → mecanismo de humedad no evaluable; sin versión de sensibilidad
- *BoM ACCESS-S2*: sin versión de sensibilidad
- *NorCPM1 (BCCR) NorCPM1 (i2)*: sistema de investigación (no C3S)
