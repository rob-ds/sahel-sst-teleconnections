# sahel-sst-teleconnections

Analysis code for the SST-forced teleconnections to Sahel rainfall from three ocean basins (tropical
Pacific, tropical Atlantic and Mediterranean) in observations, ERA5 and 16 seasonal forecast
systems (15 from C3S plus NorCPM1). It runs a Maximum Covariance Analysis between SST and JAS Sahel
precipitation for 1993-2016, then measures how well each system reproduces the observed
teleconnection, its mechanism and the resulting rainfall skill.

- Paper: "Mechanism fidelity as a bottleneck for monsoon rainfall predictability: a multi-system
  attribution for SST-driven teleconnections to the Sahel", Suárez-Moreno and Svendsen, submitted
- Conventions needed to reproduce the analysis: `docs/methods_notes.md`

## Reproduce the submitted version

The version submitted for peer review is the tag `v1.0.1-submitted`. It is the code of
`v1.0-submitted` with the data download notes added to this README:

```bash
git clone https://github.com/rob-ds/sahel-sst-teleconnections.git
cd sahel-sst-teleconnections
git checkout v1.0.1-submitted
```

Then set up the environment ([Install](#install)), get the data ([Data](#data)) and run the steps
in the order of [Run the pipeline](#run-the-pipeline), the [Figures](#figures) and
[Check the numbers](#check-the-numbers).

## Install

Linux x86-64. The explicit lock file reproduces the exact environment:

```bash
conda create -n sahelsst --file conda-linux-64.lock
conda activate sahelsst
pip install --no-deps -e .
pytest
```

On another platform, use `conda env create -f environment.yml`. It pins the direct dependencies
only, so transitive packages can differ.

Without data, the tests that need `data/interim` skip.

## Quick check without raw data

```bash
conda create -n sahelsst --file conda-linux-64.lock
conda activate sahelsst
pip install --no-deps -e .
pytest                          # 67 pass, 19 skip without data
```

The 19 that skip need the `data/interim` written by the full pipeline:

- `tests/test_manuscript_numbers.py`, 8 tests: the regression of the quoted numbers. Its
  `undefined_precip` group also needs the raw GPCC files.
- `tests/test_cluster_bootstrap.py`, 11 tests: the cluster bootstrap over systems on the real cells.

The derived tables will be in a Zenodo dataset, built from `release/zenodo_data/`; its
`SHA256SUMS` checks the download. They are for reading and reuse: they leave out the NorCPM1 rows
and the NetCDF fields, so neither the regression test nor the data tests run from them. To run
those, rebuild `data/interim` with the pipeline below.

## Data

Nothing under `data/raw`, `data/interim` or `data/processed` is in this repository.

| Source | How to get it |
|---|---|
| C3S seasonal hindcasts, ERA5 | `scripts/01_download.py`. Needs a [CDS API key](https://cds.climate.copernicus.eu/how-to-api) in `~/.cdsapirc`. Before the first request, accept the license of each dataset on its CDS web page: `reanalysis-era5-single-levels-monthly-means`, `reanalysis-era5-pressure-levels-monthly-means`, `seasonal-monthly-single-levels` and `seasonal-monthly-pressure-levels` |
| NOAA OISST v2.1, GPCC v2022 | `scripts/02_download_obs.py`. GPCC is downloaded for 1921-2020. Only Figs. S18 and S19 use the decades before 1981 |
| NorCPM1 | Provided by the NorCPM team, from whom they are available on request (Bethke et al. 2021). Set `norcpm1_raw` in `paths.local.yaml`. See [NorCPM1](#norcpm1) below |
| HadISST1 | Only for Figs. S18 and S19. Download `HadISST_sst.nc.gz` from the [Met Office Hadley Centre](https://www.metoffice.gov.uk/hadobs/hadisst/data/download.html), decompress it and set `hadisst_raw` in `paths.local.yaml`. The code reads this monthly 1° file as it is |

### NorCPM1

This version needs NorCPM1 for the full pipeline. If `norcpm1_raw` is not set,
`03_preprocess.py --source all` processes the other sources, reports the NorCPM1 jobs as failed and
exits with an error. `03b_moisture_flux.py` and `03d_mean_state.py` report NorCPM1 as failed and go
on with the other systems.

The NorCPM1 reforecasts (setup i2) are provided by the NorCPM team, from whom they are available on
request. Reference: Bethke et al. (2021). `adapt_norcpm1` in `src/sahelsst/preprocess/adapters.py`
reads one file per variable and start date:

```
<norcpm1_raw>/monthly/netcdf/norcpm-cf-system1_hindcast1_<YYYY><MM>15/<variable>_bccr_1_<YYYY>_<M>.nc4
```

- `<YYYY>` runs from 1993 to 2016.
- The start months are April, May and June: `<MM>` is `04`, `05`, `06` and `<M>` is `4`, `5`, `6`.
- `<variable>` is one of `sea_surface_temperature`, `total_precipitation`,
  `mean_sea_level_pressure`, `u200_component_of_wind`, `u850_component_of_wind`,
  `v200_component_of_wind`, `v850_component_of_wind` and `specific_humidity_850`.
- Each file holds one data variable with dimensions `ensemble0`, `forecast_time1`, `g0_lat_2` and
  `g0_lon_3`.

The NorCPM1 tree also has a `monthly/netcdf_derived` folder. The code does not read it.

Without NorCPM1, the C3S, ERA5 and observation steps run per source:
`03_preprocess.py --source c3s` (or `era5`, `oisst`, `gpcc`) and `03b_moisture_flux.py --source c3s`
(or `era5`). `03d_mean_state.py` has no `--source` option. The steps from `04_screen_sst.py` on use
the systems they find in `data/processed`, so they would run with 15 systems. This version has not
been run that way. Some outputs assume 16 systems: the stippling in Fig. 5 (at least 12 systems),
`scripts/norcpm1_vs_c3s.py` and the number check against `tests/reference/manuscript_numbers.csv`.

### Storage

Storage defaults to `data/` inside the repository. To use external drives:

```bash
cp paths.local.yaml.example paths.local.yaml    # then edit the paths
python scripts/setup_storage.py                 # creates the symlinks; safe to re-run
```

`python scripts/download_status.py` reports the progress of the CDS download: files done, volume,
the file in progress and the failures recorded in the log.

The derived tables behind the manuscript go in the Zenodo dataset. They exclude NorCPM1 per
cell (see its `README_data.md`), so the full pipeline below needs the source data.
`python scripts/build_zenodo_data.py` builds that package in `release/zenodo_data/` from a complete
`data/interim`.

## Run the pipeline

Run in this order. Each step reads what the previous ones wrote. `--detrend` runs the supplementary
branch on linearly detrended fields.

Disk and time, from the 2026 runs:

- Disk: raw downloads more than 40 GB (the download logs record 40.8 GB for 20 of the files),
  `data/processed` 7.5 GB, `data/interim` 0.12 GB.
- Downloads: hours to days, set by the CDS queue. One batch of 16 requests took about 7 h.
- Processing on 8 cores: about a day or more. The longest steps are `03b_moisture_flux.py` and
  `03d_mean_state.py`, about 4 h each. Each run of `11_bootstrap_mechanism.py` or
  `14_bootstrap_combined.py` takes about 1.5-2 h (the November 2026 `--detrend` runs took 1 h 45 min
  and 2 h on 12 cores). The logs do not time every step.

```bash
python scripts/01_download.py --source all
python scripts/02_download_obs.py
python scripts/03_preprocess.py --source all --jobs 8
python scripts/03b_moisture_flux.py --source all
python scripts/03c_eccc_combine.py
python scripts/03d_mean_state.py

for flag in "" "--detrend"; do
    python scripts/04_screen_sst.py $flag
    python scripts/05_run_mca.py $flag
    python scripts/06_metrics.py $flag
    python scripts/07_bootstrap.py $flag --jobs 8
    python scripts/08_mechanism.py $flag
    python scripts/08_mechanism.py $flag --local
    python scripts/11_bootstrap_mechanism.py $flag
    python scripts/11_bootstrap_mechanism.py $flag --local
    python scripts/14_bootstrap_combined.py $flag
done

python scripts/23_mca_expansion.py
python scripts/24_meanstate_bias.py
python scripts/27_gate_sensitivity.py
python scripts/29_rain_skill_a2.py
```

Every script accepts `--help`, which prints its usage and does nothing else. Run without options,
a script does its work and rewrites its outputs.

## Figures

PNGs go to `figures/diagnostic/`. The number in the file name is the manuscript number.

| Figure | Command |
|---|---|
| 1 | `python scripts/16_regions.py` |
| 2 | `python scripts/18_obs_teleconnections.py` |
| 3 | `python scripts/15_mechanism_obs.py` |
| 4 | `python scripts/20_taylor_msss.py` |
| 5 | `python scripts/17_footprint.py` |
| 6 | `python scripts/10_trajectories.py` |
| 7 | `python scripts/09_scatter_mechanism.py --layout synthesis` |
| 8 | `python scripts/25_meanstate_bias_map.py` |
| 9 | `python scripts/28_rpc_amplitude.py` |
| 10 | `python scripts/30_rain_skill_closure.py` |
| S1 | `python scripts/19_screening.py` |
| S2, S5, S8 | `python scripts/31_systems_sst.py --lead 1` (then `--lead 2`, `--lead 3`) |
| S3, S6, S9 | `python scripts/32_systems_precip.py --lead 1` (then `--lead 2`, `--lead 3`) |
| S4, S7, S10 | `python scripts/33_systems_series.py --lead 1` (then `--lead 2`, `--lead 3`) |
| S11 | `python scripts/10_trajectories.py --metric large` |
| S12 | `python scripts/10_trajectories.py --metric local` |
| S13 | `python scripts/34_systems_mechanism.py` |
| S14 | `python scripts/09_scatter_mechanism.py --layout synthesis --detrend` |
| S15 | `python scripts/26_meanstate_budget.py` |
| S16 | `python scripts/28_rpc_amplitude.py --supp` |
| S17 | `python scripts/30_rain_skill_closure.py --detrend` |
| S18, S19 | `python scripts/obs_window_similarity.py --stage all` |

## Tables

| Table | Command | Output |
|---|---|---|
| 1 | `python scripts/21_table1_systems.py` | `docs/tables/table1_systems.md` |
| 2 | `python scripts/manuscript_numbers.py` | checks its values against `tests/reference/manuscript_numbers.csv`; they come from `fig6_stats.csv` to `fig9_stats.csv` in `data/interim/metrics` |
| S1 | `python scripts/27_gate_sensitivity.py` | `docs/table_S1_gate_sensitivity.md` |
| S2 | `python scripts/table_provenance.py` | `docs/tables/table_S2_data_provenance.md` |
| S3 | `python scripts/table_domains.py` | `docs/tables/table_S3_domains.md` |

## Check the numbers

After the pipeline and the figures, which also write the statistics tables, write the remaining
summaries:

```bash
python scripts/summary_by_basin.py
python scripts/predictor_independence.py
python scripts/sst_stippling_fraction.py
python scripts/undefined_precip_points.py
python scripts/norcpm1_vs_c3s.py
python scripts/cluster_robustness_centre.py
```

`python scripts/manuscript_numbers.py` then recomputes 863 quoted numbers from `data/interim` and
compares them with `tests/reference/manuscript_numbers.csv`. It ends with "N compared, M skipped,
K mismatches": a group whose data are missing is skipped with a warning, and the exit code is
non-zero only on mismatches. It also runs as part of `pytest`. See `tests/reference/README.md`.

## Layout

```
config/config.yaml   periods, regions, systems, significance settings
scripts/             pipeline steps, figures and tables; the prefix is the pipeline order
scripts/extra/       exploratory scripts, not used for the paper
src/sahelsst/        installable package: core statistics, data, preprocessing, analysis, plotting
tests/               pytest suite and the reference numbers
docs/                methods notes, data provenance, tables
```

## Citation and license

Cite the archived release through `CITATION.cff`. Code: MIT, see `LICENSE`.
