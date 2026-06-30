**Tabla S3.** Procedencia de los datos. Observaciones (GPCC, OISST) con versión / DOI / fecha de acceso desde el manifiesto reproducible `data_provenance.json` (sha256 en el repo); reanálisis y forecasts del Climate Data Store de Copernicus. Todo recortado a la ventana común JAS 1993–2016 y regrid a malla de 1°.

| Conjunto | Variable / uso | Versión | Resolución nativa | Periodo usado | Fuente · DOI / URL | Acceso |
|---|---|---|---|---|---|---|
| GPCC Full Data Monthly | Precipitación → footprint del Sahel (coef. de respuesta Z) | v2022 1.0deg | 1.0° | 1981–2020 (usado 1993–2016) | DWD · DOI [10.5676/DWD_GPCC/FD_M_V2022_100](https://doi.org/10.5676/DWD_GPCC/FD_M_V2022_100) | 2026-06-15 |
| NOAA OISST | SST → predictor (índices de cuenca, mapas homogéneos) | v2.1 highres | 0.25° | 1981– (usado 1993–2016) | NOAA PSL · psl.noaa.gov (THREDDS) | 2026-06-15 |
| ERA5 reanalysis | u, v y q en 850 hPa; χ₂₀₀ → diagnóstico de mecanismo | ERA5 | ~0.25° (regrid 1°) | 1993–2016 | Copernicus C3S/CDS · Hersbach et al. (2020), DOI [10.24381/cds.6860a573](https://doi.org/10.24381/cds.6860a573) | — |
| C3S seasonal multi-system | Reforecasts SST/precip/viento de los 16 sistemas (Tablas 1, S2) | C3S seasonal (CDS) | nativo → regrid 1° | reforecast común 1993–2016 | Copernicus CDS · *Description of the C3S seasonal multi-system* | — |
