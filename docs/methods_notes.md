# Methods notes

Conventions needed to reproduce the analysis. Parameters live in `config/config.yaml`; this note
says where each convention is applied in the code.

## Data and preprocessing

- Season and period: JAS means, 1993-2016, for observations and every forecast system.
- Leads: lead 1, 2 and 3 are the forecasts started in June, May and April. Each covers the full
  JAS season (`LEAD_TO_START` in `src/sahelsst/preprocess/pipeline.py`).
- Forecasts enter as the ensemble mean of all members. The amplitude and calibration diagnostics
  are the exception (see below).
- Anomalies: each field minus its own 1993-2016 climatology, per lead and grid point for the
  forecasts, which removes the lead-dependent drift, and per grid point for observations and ERA5
  (`anomaly_drift`).
- Regridding: everything goes to a common 1° grid with xESMF. Precipitation is regridded
  conservatively, all other fields bilinearly (`regrid_to_1deg`, `_regrid_method` in
  `scripts/03_preprocess.py`). Fields already on the 1° grid (GPCC) are not regridded.
- Derived fields: velocity potential χ200 from u and v at 200 hPa with `windspharm`, and moisture
  flux qV at 850 hPa from the full fields, before the anomaly step. Its convergence −∇·(qV) at
  850 hPa is taken from the flux anomaly by centred finite differences on the sphere, in the
  analysis layer (`src/sahelsst/analysis/mechanism.py`).
- CanSIPS: each version enters as one system built from its two component models
  (`scripts/03c_eccc_combine.py`). Linear fields are the mean of the component anomalies; the
  moisture flux is recomputed from the combined full fields.
- Observations: SST from NOAA OISST v2.1, rainfall from GPCC Full Data Monthly v2022, circulation
  and humidity from ERA5 monthly means.

## SST skill test

- Pointwise anomaly correlation (ACC) between the system and observed SST at each grid point of the
  basin box. A point counts as significant when its ACC exceeds the one-sided 5 % critical value
  for the effective degrees of freedom of that point (Bretherton et al. 1999), that is, raw
  p < 0.05 with no false discovery rate control.
- Field significance (Livezey and Chen 1983): the statistic is the area fraction of significant
  points. Its null distribution comes from 1000 coupled phase-randomised surrogates of the system
  field (Ebisuzaki 1997), seed 0, which keep its spatial autocorrelation; each surrogate is
  correlated with the observations and counted against the same critical values. A cell passes
  when at most 5 % of the surrogates reach the observed fraction (`acc_field_significance` in
  `src/sahelsst/analysis/sst_skill.py`, `src/sahelsst/analysis/screening.py`).
- The pointwise map in Fig. S1 uses Benjamini-Hochberg false discovery rate control at 5 %
  (Wilks 2016). It is for display only and does not enter the count.
- The test excludes no cell from the fidelity analysis: fidelity is computed for every cell. It
  decides which systems enter the multi-model composites and the fits over passing cells.
  `scripts/27_gate_sensitivity.py` repeats those fits with alternative tests (Table S1).

## Maximum Covariance Analysis

- One MCA per cell: observations per basin and lead, and each system per basin and lead with its
  own fields. Observed expansion coefficients are never projected onto model fields
  (`src/sahelsst/analysis/mca_teleconnection.py`).
- Left field: SST anomaly in physical units over the basin box. Right field: rainfall standardised
  to a z-score at each grid point over the Sahel box. Points with missing values or zero variance
  are dropped.
- Mode 1 is the mode analysed; mode 2 is kept for diagnostics. The squared covariance fraction
  (SCF) of a mode is its squared singular value over the sum of all squared singular values.
- Sign convention: the mode is multiplied by ±1 so that the SST expansion coefficient U correlates
  positively with the cos(lat)-weighted mean SST of the basin box. U > 0 means a warm basin
  (`_resolve_sign` in `src/sahelsst/core/mca.py`). Z is the rainfall expansion coefficient.
- Maps: SST and rainfall are regressed onto the standardised U over regression domains wider than
  the MCA boxes (`regression_domains` in the config). The rainfall footprint used in the fidelity
  metrics stays on the Sahel box.
- Weak-mode flag: a basin whose observed mode 1 has an SCF below 70 % is flagged in the bootstrap
  output (`evaluable`, `SCF_MIN` in `scripts/07_bootstrap.py`). The flag is informational and
  excludes nothing.

## Fidelity metrics

- A system's pattern is compared with the observed one by a weighted congruence over the domain
  where observations are valid. Weights are cos(lat) times the magnitude of the observed regression
  (`src/sahelsst/analysis/metrics.py`).
- Mechanism: the same comparison on the circulation regressed onto U. Large-scale signature: χ200
  for the Pacific, 850 hPa moisture flux for the Atlantic and the Mediterranean. Local signature:
  moisture flux convergence at 850 hPa in every basin. The combined mechanism metric is the mean of
  the two signatures.

## Rainfall skill

- Per cell, the system's rainfall anomaly is projected onto the observed footprint, the observed
  rainfall regressed onto the observed U, over the Sahel box with cos(lat) weights. The skill is
  the ACC of that projection with the observed Z over 1993-2016 (`scripts/29_rain_skill_a2.py`).
- The projection uses the grid points valid in both observations and the system.

## Mean-state bias

- Climatologies are the 1993-2016 JAS means of q, u and v at 850 hPa, per lead for the systems
  (`scripts/03d_mean_state.py`). The reference is ERA5. Below, q and V are these climatologies and
  δ is the system minus ERA5.
- Error field: the climatological moisture flux convergence −∇·(qV) at 850 hPa of the system minus
  that of ERA5. It splits exactly, point by point, into three fields: thermodynamic −∇·(V_ERA5 δq),
  dynamic −∇·(q_ERA5 δV) and cross −∇·(δV δq).
- Each of the four fields, the total error and its three terms, is summarised by the same
  cos(lat)-weighted root-mean-square over the basin's local domain (`scripts/24_meanstate_bias.py`).
  These RMS values do not add up to that of the total.
- The link with fidelity is an added-variable construction with SST skill as the control: the bias
  and the fidelity are each regressed on the SST ACC, and the residuals are compared
  (`scripts/26_meanstate_budget.py`).

## Amplitude and calibration

These diagnostics use the per-member basin SST indices instead of the ensemble mean
(`scripts/28_rpc_amplitude.py`).

- Amplitude ratio: standard deviation of the ensemble-mean index over that of the observed index.
- Ratio of predictable components (Eade et al. 2014): RPC = ACC / (σ_em / σ_mem), where σ_em is the
  standard deviation of the ensemble mean and σ_mem the square root of the mean per-member variance.
- Finite-ensemble correction: the signal variance is σ_em² minus the intra-ensemble variance over
  N, with N the number of members that carry data.

## Significance of maps

Regression maps: permutation test on the regression slope with 1000 permutations, followed by
Benjamini-Hochberg false discovery rate control at 5 %, seed 0 (`src/sahelsst/core/regression.py`,
`src/sahelsst/core/stats.py`).

## Bootstrap schemes

All intervals are 95 % percentile intervals, with 1000 replicates and seed 0 unless a script's
`--seed` or `--n-boot` says otherwise.

- Per cell (`07_bootstrap.py`, `11_bootstrap_mechanism.py`): the 24 years are resampled with
  replacement, paired between observations and system, and the metric is recomputed on each
  replicate. The same seed gives every cell the same resampled years.
- Combined mechanism (`14_bootstrap_combined.py`): one resampling of the years per replicate
  drives both signatures, so their mean keeps their covariance.
- Amplitude and RPC (`28_rpc_amplitude.py`): years resampled per cell, and for basin medians once
  per replicate and shared by all cells of the basin.
- Statistics across cells, such as the partial correlations between mechanism fidelity and
  rainfall skill (`29_rain_skill_a2.py`): cluster bootstrap over systems. Systems are resampled
  with replacement and each keeps all its cells.

## Detrending

The primary analysis uses the full signal, without filtering or detrending. The supplementary
branch (`--detrend`) removes a least-squares linear trend at each grid point over 1993-2016 before
the MCA, the regressions and the sign index (`linear_detrend`). This includes every circulation
field regressed onto U for the mechanism signatures, in the point estimate and in the year
bootstrap (before resampling); until 2026-11-24 those fields kept their trend, which left the point
fidelities unchanged but leaked into the bootstrap intervals. It is applied in the analysis layer;
the files in `data/processed` are never detrended.

## Domains

All boxes are [lon_min, lon_max, lat_min, lat_max] in degrees, longitudes −180 to 180, set in
`config/config.yaml` and listed in Table S3 of the supplement.

| Domain | Box | Use |
|---|---|---|
| Sahel | −15, 15, 10, 18 | MCA rainfall field, rainfall footprint, rainfall skill |
| Tropical Pacific | −170, −80, −10, 5 | MCA SST field |
| Tropical Atlantic | −30, 10, −20, 5 | MCA SST field |
| Mediterranean | −5, 37, 30, 46, without the Black Sea and the Bay of Biscay | MCA SST field |
| West Africa | −25, 35, 0, 30 | rainfall regression maps |
| Mechanism sectors | Table S3; `mechanism_sectors` and `mechanism_sectors_local` in the config | circulation fidelity, mean-state bias (local) |
