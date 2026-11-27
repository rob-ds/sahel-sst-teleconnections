"""Contract test for the detrended mechanism bootstrap.

With `detrend=True` the MCA inputs (SST, precip) are linearly detrended before U is computed.
The circulation fields regressed onto U must be detrended too: at the point estimate U is
orthogonal to a ramp and a trend in the field cannot reach the slope, but in the year bootstrap
U is re-estimated on resampled years, that orthogonality is lost and a field trend leaks into
the replicate slopes. Pure unit test on synthetic fields (no data on disk).
"""

import numpy as np
import pytest
import xarray as xr

from sahelsst.analysis import mca_teleconnection as MT
from sahelsst.analysis import mechanism as ME
from sahelsst.preprocess import pipeline as P

YEARS = np.arange(1993, 2017)
LAT = np.arange(0.0, 10.0, 2.0)
LON = np.arange(0.0, 12.0, 2.0)
BOX = (0.0, 10.0, 0.0, 8.0)


def _field(rng):
    return xr.DataArray(rng.standard_normal((YEARS.size, LAT.size, LON.size)),
                        coords={"year": YEARS, "lat": LAT, "lon": LON},
                        dims=("year", "lat", "lon"))


def _ramp(amp):
    """Linear trend in time with a different amplitude at each point (year, lat, lon)."""
    t = xr.DataArray(YEARS - YEARS.mean(), coords={"year": YEARS}, dims="year")
    w = xr.DataArray(np.linspace(0.5, 2.0, LAT.size * LON.size).reshape(LAT.size, LON.size),
                     coords={"lat": LAT, "lon": LON}, dims=("lat", "lon"))
    return amp * t * w


def _cell_fields(rng):
    """Detrended MCA inputs, as MT._cell_fields returns them with detrend=True."""
    def ts(n):
        da = xr.DataArray(rng.standard_normal((YEARS.size, n)) + 0.3 * (YEARS - YEARS.mean())[:, None],
                          coords={"year": YEARS}, dims=("year", "space"))
        return P.linear_detrend(da)
    y = ts(8)
    return {"y_box": y, "z_box": ts(6), "sidx": y.mean("space"), "years": YEARS}


@pytest.fixture
def setup(monkeypatch):
    rng = np.random.default_rng(1)
    cf = {"sys": _cell_fields(rng), "obs": _cell_fields(rng)}
    fields = {"obs": _field(rng), "sys": _field(rng)}
    monkeypatch.setattr(ME, "_sector", lambda cfg, basin, local=False: (BOX, ["mslp"]))
    monkeypatch.setattr(ME.SC, "load_sst", lambda system, lead, cfg: "sys")
    monkeypatch.setattr(MT, "load_precip", lambda system, lead, cfg: None)
    monkeypatch.setattr(MT, "load_obs_precip", lambda cfg: None)
    monkeypatch.setattr(MT, "_cell_fields",
                        lambda sst, pcp, cfg, basin, *, detrend: cf[sst])
    trend = {"amp": 0.0}

    def source(system, lead, cfg):
        key = "obs" if system == "obs" else "sys"
        return lambda var: fields[key] + _ramp(trend["amp"])
    monkeypatch.setattr(ME, "_source", source)

    def run(amp, detrend):
        trend["amp"] = amp
        kw = dict(cfg={}, sst_obs="obs", precip_obs=None, detrend=detrend, n_boot=200, seed=0)
        return (ME.bootstrap_mechanism_combined("sys", "PAC", 1, **kw),
                ME.bootstrap_mechanism("sys", "PAC", 1, **kw))
    return run


def test_detrended_bootstrap_ignores_circulation_trend(setup):
    comb0, single0 = setup(0.0, detrend=True)
    comb1, single1 = setup(5.0, detrend=True)
    for k in comb0:
        np.testing.assert_allclose(comb1[k], comb0[k], rtol=0, atol=1e-10)
    for k in single0:
        np.testing.assert_allclose(single1[k], single0[k], rtol=0, atol=1e-10)


def test_trend_would_leak_without_field_detrend(setup):
    """Sensitivity of the test: the same trend does move the replicates when not removed."""
    comb0, _ = setup(0.0, detrend=False)
    comb1, _ = setup(5.0, detrend=False)
    assert np.max(np.abs(comb1["mean"] - comb0["mean"])) > 1e-3


def test_detrended_point_slopes_ignore_circulation_trend():
    """Point estimate: slopes of the detrended field on a detrended U do not see the trend."""
    rng = np.random.default_rng(2)
    u = P.linear_detrend(xr.DataArray(rng.standard_normal(YEARS.size), coords={"year": YEARS},
                                      dims="year")).values
    fld = _field(rng)
    p0 = ME.regress_on_u(fld, u, YEARS, BOX, detrend=True)
    p1 = ME.regress_on_u(fld + _ramp(5.0), u, YEARS, BOX, detrend=True)
    np.testing.assert_allclose(p1.values, p0.values, rtol=0, atol=1e-10)
