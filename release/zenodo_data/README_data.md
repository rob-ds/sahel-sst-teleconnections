# Derived data: SST-forced teleconnections to Sahel rainfall in seasonal forecast systems

Derived statistics behind the manuscript figures and tables: skill, MCA scalars, teleconnection
fidelity, mechanism, mean-state bias, amplitude, rainfall skill and their uncertainty, per forecast
system, basin and lead, plus the aggregates computed from them.

- Authors: Roberto Suárez-Moreno (ORCID 0000-0001-6389-7060), Lea Svendsen (ORCID 0000-0002-0181-3332)
- Dataset DOI: `ZENODO_DATA_DOI`
- Code: `ZENODO_CODE_DOI`, https://github.com/rob-ds/sahel-sst-teleconnections
- Licence of this dataset: CC BY 4.0, except for the terms of the sources below

## Contents

`data/` keeps the layout of `data/interim` in the code. `MANIFEST.csv` lists each file with its rows,
the NorCPM1 rows removed, and its size. `SHA256SUMS` holds the checksums:

```bash
sha256sum -c SHA256SUMS
```

| Path | Content |
|---|---|
| `data/screening/` | SST screening and Taylor statistics per system, basin and lead |
| `data/mca/` | Scalars of the MCA per cell |
| `data/metrics/` | Fidelity, mechanism, bias, amplitude and skill per cell; bootstrap intervals; statistics of each figure |
| `data/*.csv` | Comparison with sliding observed windows (Figs. S18 and S19) |

The domain is 1993-2016 JAS unless a file says otherwise. A cell is one system, basin and lead.
Files ending in `_detrend` come from the branch on linearly detrended fields.

**File names are not figure numbers.** CSVs named `fig5_`, `fig7_`, `figS16_` and so on kept their
names when the figures were renumbered. Read the emitting script in the code archive to see which
figure a file serves.

## NorCPM1 is excluded

NorCPM1 hindcasts were provided by the NorCPM team and we do not yet have permission to redistribute
values derived from them. **The NorCPM1 rows are available on request, pending permission from the
NorCPM team.**

- Every row naming NorCPM1 was removed. This includes the leave-one-out rows that drop it.
- The per-cell comparison of NorCPM1 with the C3S systems is left out.
- `metrics/partial_r_without_norcpm1.csv` stays. It holds statistics of the full sample and of the
  C3S-only sample, with no NorCPM1 value.
- Medians, correlations and intervals in the aggregate files still include NorCPM1 where the
  manuscript's do. They are the published statistics.

As a result, the aggregates that include NorCPM1 cannot be recomputed from this dataset alone, and
the code's number regression test does not run from it. To reproduce them, obtain the source data
and run the pipeline in the code archive.

## Sources and terms

No source field is redistributed here, only statistics derived from them.

| Source | Citation | Terms |
|---|---|---|
| C3S seasonal forecasts (15 systems) | Copernicus Climate Change Service; see Table 1 of the manuscript for each system | CC BY 4.0. Generated using Copernicus Climate Change Service information. Non-European centres are acknowledged as sources in Table 1 |
| ERA5 monthly means | Hersbach et al. (2023), doi:10.24381/cds.f17050d7 (single levels), doi:10.24381/cds.6860a573 (pressure levels) | CC BY 4.0. Generated using Copernicus Climate Change Service information |
| NOAA OISST v2.1 | Huang et al. (2021), doi:10.25921/RE9P-PT57 | US government data |
| GPCC Full Data Monthly v2022 | Schneider et al. (2022), doi:10.5676/DWD_GPCC/FD_M_V2022_100 | **Licence still to be confirmed with DWD.** This dataset holds derived statistics only |
| HadISST1 | Rayner et al. (2003), doi:10.1029/2002JD002670 | Open Government Licence. © Crown Copyright, Met Office. Used for `obs_window_*` and `footprint_similarity_*` |

HadISST1 reference: Rayner, N. A., Parker, D. E., Horton, E. B., Folland, C. K., Alexander, L. V.,
Rowell, D. P., Kent, E. C. and Kaplan, A. (2003). Global analyses of sea surface temperature, sea
ice, and night marine air temperature since the late nineteenth century. *J. Geophys. Res.* 108(D14),
4407.

## How to rebuild

`python scripts/build_zenodo_data.py` in the code archive rebuilds this package from a complete
`data/interim`. Its filter is the definition of what was removed.
