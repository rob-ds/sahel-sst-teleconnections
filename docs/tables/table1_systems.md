**Table 1.** Seasonal forecast systems analysed (common reforecast 1993–2016, JAS season): both versions of each centre when both are in, 16 systems in total. *Version* = operational at the snapshot of the CDS catalogue (2026-06-04) or previous generation of the same centre. All analysed over the common window 1993–2016 (24 years, verified in the cube); *Period* = native availability when it exceeds that window. † = value pending verification against the literature.

| Centre — system | Version | Period | Initialisation | Ensemble (hindcast) | Atmosphere (model — resolution) | Ocean (model — resolution) | Reference |
|---|---|---|---|---|---|---|---|
| ECMWF — SEAS5.1 | operational | 1981–2016 | 1st of each month | 25 | IFS Cy43r1 — TCO319 (~36 km), 91 levels | NEMO v3.4 — ORCA 0.25°, 75 levels | Johnson et al. (2019) |
| ECMWF — SEAS5 | previous generation | 1981–2016 | 1st of each month | 25 | IFS Cy43r1 — TCO319 (~36 km), 91 levels | NEMO v3.4 — ORCA 0.25°, 75 levels | Johnson et al. (2019) |
| UKMO — GloSea6-GC3.2 | previous generation | 1993–2016 | 1, 9, 17, 25 of each month | 28 (7/start) | UM GA7.2 — N216 (~60 km), 85 levels | NEMO v3.6 GO6 — ORCA 0.25°, 75 levels | MacLachlan et al. (2015); Williams et al. (2018) |
| Météo-France — System 9 | operational | 1993–2024 | last and penultimate Thursday of the previous month | 31† (config; confluence: 15 hindcast) | ARPEGE 6.5 — TL359 (~0.5°), 137 levels | NEMO 4.2 — ORCA 0.25°, 75 levels | Specq et al. (2025) |
| Météo-France — System 8 | previous generation | 1993–2018 | last and penultimate Thursday of the previous month | 25† (12 each / 1) | ARPEGE 6.4 — TL359 (~0.5°), 137 levels | NEMO 3.6 — ORCA 0.25°, 75 levels | Batté et al. (2021) |
| DWD — GCFS2.2 | operational | 1993–2023 | 1st of each month | 30 | ECHAM6.3 — T127 (~100 km), 95 levels | MPIOM — TP04 0.4°, 40 levels | Fröhlich et al. (2021) |
| DWD — GCFS2.1 | previous generation | 1993–2019 | 1st of each month | 30 | ECHAM6.3.05 — T127 (~100 km), 95 levels | MPIOM 1.6.3 — 0.4°, 40 levels | Fröhlich et al. (2021) |
| CMCC — SPS4 (CMCC-CM3) | operational | 1993–2022 | 1st of each month | 30 | CAM — ~0.5°, 83 levels | NEMO v3.6 — ORCA 0.25°, 75 levels | Sanna et al. (2025) |
| CMCC — SPS3.5 (CMCC-CM2) | previous generation | 1993–2016 | 1st of each month | 40 | CAM 5.3 — 0.5°, 46 levels | NEMO v3.4 — ORCA 0.25°, 75 levels | Gualdi et al. (2020) |
| JMA — CPS4 | operational | 1991–2020 | 2 starts offset by 15 days | 10 (5/start) | JMA-GSM — TL319 (~55 km), 128 levels | MRI.COM — tripolar 0.25°, 60 levels | Kubo et al. (2025) |
| JMA — CPS3 | previous generation | 1991–2020 | 2 starts offset by 15 days | 10 (5/start) | JMA-GSM — TL319 (~55 km), 100 levels | MRI.COM v4.6 — 0.25°, 60 levels | Hirahara et al. (2023) |
| ECCC — CanSIPSv3 (CanESM5.1 + GEM5.2-NEMO) | operational | 1980–2023 | last and 5th-to-last day of the previous month | 20 + 20 (combined) | CanESM5.1: T63 (~2.8°), 49 levels / GEM5.2: ~1.1°, 85 levels | ORCA 1°, 45 / 50 levels | Lin et al. (2020); Sigmond et al. (2023) |
| ECCC — CanSIPSv2 (CanCM4i + GEM-NEMO) | previous generation | 1980–2010 | last day of the previous month | 10 + 10 (combined) | CanCM4i: T63 / GEM-NEMO: ~1.4°† | ORCA 1°† | Lin et al. (2020) |
| NCEP — CFSv2 | operational | 1981–2010 | every 5 days, 4/day | 24 (4/start) | NCEP GFS — T126 (~1°), 64 levels | GFDL MOM4 — 0.25–0.5°, 40 levels | Saha et al. (2014) |
| BoM — ACCESS-S2 | operational | 1981–2018 | 1st + last 10 days of the previous month | 27 | UM GA7.2 — N216 (~60 km), 85 levels | NEMO v3.6 GO6 — ORCA 0.25°, 75 levels | Wedd et al. (2022) |
| NorCPM1 (BCCR) — NorCPM1 (i2) | operational | 1993–2020 | 1st of each month | ~30 | CAM4-Oslo — 1.9°×2.5°, 26 levels | BLOM — 1°, 53 levels | Bethke et al. (2021) |

Notes:
- *ECCC CanSIPSv3 (CanESM5.1 + GEM5.2-NEMO)*: 2 combined components (D-11)
- *ECCC CanSIPSv2 (CanCM4i + GEM-NEMO)*: 2 combined components (D-11)
- *NCEP CFSv2*: no q850 → moisture mechanism not assessable; no sensitivity version
- *BoM ACCESS-S2*: no sensitivity version
- *NorCPM1 (BCCR) NorCPM1 (i2)*: research system (not C3S)
- *UKMO*: analysed with GloSea6-GC3.2; the operational GC5.1 version only has March starts in the CDS and does not form JAS at leads 1–3 (`forecast.analysis_exclude`).
