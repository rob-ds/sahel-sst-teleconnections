"""Preprocessing (D-9 / D-16): source adapters + uniform pipeline.

Flow: `adapters` normalizes each raw source (C3S, ERA5, NorCPM1, OISST, GPCC) to the
common model (`model`); `pipeline` applies the uniform stages up to the NEUTRAL
`processed` files (ensemble mean, JAS by lead, drift-corrected anomalies, 1° regrid).
**Detrend** and **precip standardization** are applied in the ANALYSIS LAYER.

STATUS: skeleton (2026-06-16). The deterministic stages are implemented; those depending
on the `sahelsst` env (xesmf regrid, windspharm derived fields) and the conventions to be
verified against real data (NorCPM calendar, unit conversion) are marked with
`TODO`/`NotImplementedError` to be completed and tested once the env is created.
"""
