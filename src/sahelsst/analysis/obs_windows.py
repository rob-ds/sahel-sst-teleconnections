"""Observed SST-rainfall modes in arbitrary year windows (Section 4.4, Figs. S19-S20).

The manuscript decomposes the observed teleconnection over the common reforecast window
1993-2016 with OISST + GPCC. This module runs **the same decomposition** over any year
window, using a long SST product (HadISST1, 1870-, 1 deg native) and the full GPCC Full
Data Monthly v2022 record (1921-2020 on disk), so a forecast system's rainfall footprint
can be compared against the observed mode of *earlier* decades as well.

Nothing here is a new method: the window is the only thing that changes. A window is
processed exactly as `scripts/03_preprocess.py` processes the observations
(adapt -> JAS annual mean -> anomaly against the window's own climatology -> 1 deg grid),
and the decomposition itself is `analysis.mca_teleconnection.mca_cell` with
``system="obs"`` and the window fields injected, so the basin/Sahel domains, the precip
standardisation, the MCA, the D-5 sign convention and the regression maps are the very
code the manuscript runs.

The long SST and the pre-1981 GPCC decades are read only here, to build the observed
reference of each window (Section 4.4, Figs. S19-S20). Everywhere else the manuscript keeps
OISST and 1993-2016.
"""
from __future__ import annotations

import numpy as np
import xarray as xr

from .. import config as C
from ..preprocess import adapters as A
from ..preprocess import model as MD
from ..preprocess import pipeline as P
from . import mca_teleconnection as MT
from . import screening as SC

# Sea ice is flagged -1000 in HadISST (land is already NaN).
HADISST_ICE_FLAG = -100.0

WINDOW_LENGTH = 24          # = len(1993..2016), the manuscript's reforecast window


# --------------------------------------------------------------------------- #
# Long observational fields, on the common 1 deg model
# --------------------------------------------------------------------------- #
def load_long_sst(cfg: dict | None = None) -> xr.DataArray:
    """HadISST1 monthly SST (time, lat, lon) in degC on the common model (1 deg, -180..180).

    Path from ``paths.local.yaml: hadisst_raw``. Sea-ice flags (-1000) become NaN.
    """
    cfg = cfg or C.load_config()
    path = C.local_path("hadisst_raw")
    if path is None:
        raise FileNotFoundError("missing 'hadisst_raw' in paths.local.yaml")
    ds = xr.open_dataset(path)
    ren = {}
    if "latitude" in ds.coords:
        ren["latitude"] = MD.DIM_LAT
    if "longitude" in ds.coords:
        ren["longitude"] = MD.DIM_LON
    ds = ds.rename(ren)
    da = ds["sst"].rename("sst")
    da = da.where(da > HADISST_ICE_FLAG)
    da = MD.wrap_lon_180(da.to_dataset())["sst"]
    da = MD.ensure_lat_ascending(da.to_dataset())["sst"]
    da.attrs["units"] = "degC"
    return da


def load_long_precip(cfg: dict | None = None) -> tuple[xr.DataArray, xr.DataArray]:
    """GPCC Full Data Monthly v2022, all decades on disk: (precip mm/day, gauge count).

    ``precip`` goes through the manuscript's own adapter (`adapters.adapt_gpcc`); the gauge
    count ``numgauge`` rides along on the same grid so station density can be reported per
    window.
    """
    cfg = cfg or C.load_config()
    raw = C.data_dir("raw", cfg)
    paths = sorted((raw / "gpcc").glob("full_data_monthly_v2022_*_10.nc"))
    if not paths:
        raise FileNotFoundError(f"no GPCC v2022 decade files under {raw / 'gpcc'}")
    tp = A.adapt_gpcc(paths)

    ds = xr.concat([xr.open_dataset(p)[["numgauge"]] for p in paths], dim="time")
    ng = ds["numgauge"].rename("numgauge")
    ng = MD.wrap_lon_180(ng.to_dataset())["numgauge"]
    ng = MD.ensure_lat_ascending(ng.to_dataset())["numgauge"]
    return tp, ng


def jas_annual(da: xr.DataArray) -> xr.DataArray:
    """Monthly (time, lat, lon) -> JAS mean per year (year, lat, lon)."""
    return P.extract_jas_obs(da)


def window_anomaly(jas: xr.DataArray, year0: int, year1: int) -> xr.DataArray:
    """Window slice as anomalies against **the window's own** JAS climatology, 1 deg grid.

    Same order as the observational branch of `scripts/03_preprocess.py`: slice the years,
    remove the climatology of those same years, put the field on the common 1 deg grid
    (a no-op for HadISST and GPCC, both already on it).
    """
    sub = jas.sel(year=slice(year0, year1))
    sub = P.anomaly_drift(sub, baseline=(year0, year1))
    method = "conservative" if sub.name == "tp" else "bilinear"
    return P.regrid_to_1deg(sub, method=method)


# --------------------------------------------------------------------------- #
# The observed mode of one window
# --------------------------------------------------------------------------- #
def observed_mode(
    basin: str,
    year0: int,
    year1: int,
    *,
    sst_jas: xr.DataArray,
    precip_jas: xr.DataArray,
    cfg: dict | None = None,
    n_permutations: int = 1000,
    seed: int | None = 0,
) -> MT.TeleconnectionCell:
    """Observed MCA teleconnection of `basin` over [year0, year1] (inclusive).

    Straight call into the manuscript's `mca_cell` with the window's own anomalies, so the
    SST basin domain, the Sahel/West Africa precipitation domains, the JAS season, the
    per-point precip standardisation, the MCA (D-1), the sign convention (D-5, anchored on
    the basin SST area index) and the regression of both fields on U are identical to the
    manuscript's observed decomposition. Only the window and the SST product differ.
    """
    cfg = cfg or C.load_config()
    return MT.mca_cell(
        "obs", basin, 0, cfg=cfg,
        sst_obs=window_anomaly(sst_jas, year0, year1),
        precip_obs=window_anomaly(precip_jas, year0, year1),
        detrend=False, n_permutations=n_permutations, seed=seed,
    )


def window_starts(first: int = 1921, last: int = 1993) -> list[int]:
    """Start years of the sliding windows (step 1 year), `first`..`last` inclusive."""
    return list(range(first, last + 1))


# --------------------------------------------------------------------------- #
# Gauge density of a window (GPCC numgauge)
# --------------------------------------------------------------------------- #
def gauge_density(numgauge_jas: xr.DataArray, precip_jas: xr.DataArray,
                  year0: int, year1: int, cfg: dict | None = None) -> dict[str, float]:
    """Mean GPCC gauge count per **land** grid cell over the Sahel box and over West Africa.

    JAS mean of `numgauge`, averaged over the window's years, then cos-lat area-averaged.
    GPCC writes 0 gauges over the ocean rather than NaN, so the average is taken only where
    `precip_jas` is defined throughout the window (i.e. the land cells that actually carry
    the footprint). Low values flag windows whose observed footprint rests on a thin
    station network.
    """
    cfg = cfg or C.load_config()
    sub = numgauge_jas.sel(year=slice(year0, year1)).mean("year")
    land = np.isfinite(precip_jas.sel(year=slice(year0, year1))).all("year")
    sub = sub.where(land)
    sahel = cfg["regions"]["SAHEL"]["box"]
    waf = cfg["regression_domains"]["precip"]["box"]
    return {
        "gauges_sahel": float(P.region_mean(sub, sahel)),
        "gauges_waf": float(P.region_mean(sub, waf)),
    }


# --------------------------------------------------------------------------- #
# Light (no-significance) recomputation of the observed maps, for the bootstrap
# --------------------------------------------------------------------------- #
def observed_prepped(basin: str, year0: int, year1: int, *, sst_jas, precip_jas,
                     cfg: dict | None = None) -> dict:
    """Window fields prepped once, so a bootstrap can resample years without re-cropping.

    Returns the arrays `mca_cell` builds internally: basin SST and Sahel precip for the MCA,
    the two regression fields (SST over the basin regression domain, precip over West
    Africa), the basin SST area index that anchors the sign, and the masks/coords needed to
    put a map back on its grid.
    """
    cfg = cfg or C.load_config()
    sst_w = window_anomaly(sst_jas, year0, year1)
    pcp_w = window_anomaly(precip_jas, year0, year1)

    sst_spec = SC.basin_spec(cfg, basin)
    sahel_spec = SC.basin_spec(cfg, "SAHEL")
    rd = cfg["regression_domains"]
    sst_reg_spec = {"box": rd["sst"][basin], "excludes": None}
    pcp_reg_spec = {"box": rd["precip"]["box"], "excludes": None}

    # pylint: disable=protected-access  (the manuscript's own field preparation)
    y_box = MT._prep_field(sst_w, sst_spec, detrend=False, standardize=False)
    z_box = MT._prep_field(pcp_w, sahel_spec, detrend=False, standardize=True)
    y_reg = MT._prep_field(sst_w, sst_reg_spec, detrend=False, standardize=False)
    z_reg = MT._prep_field(pcp_w, pcp_reg_spec, detrend=False, standardize=True)

    from ..core import masking as MK
    yb, _ = MK.drop_nan_columns(y_box.values)
    zb, _ = MK.drop_nan_columns(z_box.values)
    yr, yr_mask = MK.drop_nan_columns(y_reg.values)
    zr, zr_mask = MK.drop_nan_columns(z_reg.values)

    sidx = P.region_mean(SC.crop_basin(sst_w, sst_spec), sst_spec["box"],
                         sst_spec.get("excludes")).values

    return dict(
        y_box=yb, z_box=zb, y_reg=yr, z_reg=zr, sidx=sidx,
        y_reg_mask=yr_mask, z_reg_mask=zr_mask,
        y_reg_template=y_reg, z_reg_template=z_reg,
        years=y_box["year"].values,
    )


def observed_maps_from_years(prepped: dict, idx: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(SST map, rainfall footprint) of the observed mode 1 for a year selection `idx`.

    Mode-1 MCA plus regression slopes, with the same sign anchor as `mca_cell` but without
    the permutation test (the bootstrap does not use significance). Returns flat arrays over
    the valid columns of the two regression domains.
    """
    # pylint: disable=protected-access  (the manuscript's own mode-1 kernel)
    u, _ = MT._uv_mode1(prepped["y_box"][idx], prepped["z_box"][idx], prepped["sidx"][idx])
    sst_map = MT._slopes_np(u, prepped["y_reg"][idx])
    rain_map = MT._slopes_np(u, prepped["z_reg"][idx])
    return sst_map, rain_map


def domain_gather(prepped: dict, which: str, box) -> tuple[np.ndarray, np.ndarray]:
    """Index map from a flat valid-column map onto a (lat, lon) box, plus cos-lat weights.

    Built once per (window, field, domain) so a bootstrap can turn each replicate's flat map
    into the domain's point vector with a gather instead of an unstack + slice.
    """
    n = prepped[f"{which}_reg"].shape[1]
    idx_da = to_grid(prepped, np.arange(n, dtype=float), which)
    lon0, lon1, lat0, lat1 = box
    sub = idx_da.transpose("lat", "lon").sel(lat=slice(lat0, lat1), lon=slice(lon0, lon1))
    cos = np.cos(np.deg2rad(sub["lat"])).broadcast_like(sub).values.ravel()
    return sub.values.ravel(), cos


def gather(values: np.ndarray, idx: np.ndarray) -> np.ndarray:
    """Pick `values` through the index map of :func:`domain_gather` (NaN where absent)."""
    out = np.full(idx.shape, np.nan)
    ok = np.isfinite(idx)
    out[ok] = values[idx[ok].astype(int)]
    return out


def to_grid(prepped: dict, values: np.ndarray, which: str) -> xr.DataArray:
    """Put a flat map from :func:`observed_maps_from_years` back on its (lat, lon) grid."""
    from ..core import masking as MK
    template = prepped[f"{which}_reg_template"]
    mask = prepped[f"{which}_reg_mask"]
    full = MK.restore_nan_columns(values, mask)
    da = xr.DataArray(full, dims=("space",), coords={"space": template["space"]})
    return da.unstack("space")
