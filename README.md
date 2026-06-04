# sahel-sst-teleconnections

Reproducible analysis of the **SST-forced teleconnections to Sahel rainfall** from the three
driving ocean basins — **tropical Pacific, tropical Atlantic and the Mediterranean**. Maximum
Covariance Analysis (MCA/SVD) between sea-surface temperature and JAS Sahel precipitation
across reanalysis (ERA5), observations (OISST, GPCC) and C3S seasonal hindcasts, with cross
regressions of atmospheric fields onto the MCA expansion coefficients.

> Python port and methodological upgrade of an original MATLAB analysis. Companion code for
> a peer-reviewed article (*Code availability* section).

## Status

🚧 Early development. The repository scaffold and the **core methodology audit**
(`docs/methodology_decisions.md`) are in place; the core library is being implemented.

## Quick start

```bash
# 1. Create the environment (conda or mamba)
conda env create -f environment.yml
conda activate sahelsst

# 2. Install git hooks
pre-commit install

# 3. Run the tests (once the core is implemented)
pytest
```

## Layout

```
src/sahelsst/      # installable package (core math, data, preprocess, analysis, plotting)
scripts/           # thin CLI entrypoints (01_download … 04_make_figures)
config/config.yaml # single source of truth: periods, regions, models, significance
Snakefile          # reproducible pipeline (download → preprocess → analysis → figures)
tests/             # pytest + MATLAB reference baselines
data/              # gitignored — regenerated from source (CDS, GPCC, OISST)
```

## Reproducing the analysis

Data are **not** shipped with the repository (~25 GB). They are downloaded from source and
processed by the pipeline:

```bash
snakemake -c4              # run the full pipeline
# or step by step:
python scripts/01_download.py
python scripts/02_preprocess.py
python scripts/03_run_mca.py
python scripts/04_make_figures.py
```

A frozen snapshot of processed inputs and outputs will be archived on Zenodo at publication.

## License

MIT (see `LICENSE`) — *provisional, to confirm before publication.*

## Citation

See `CITATION.cff`.
