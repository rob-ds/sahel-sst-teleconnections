"""Tests del armado de peticiones CDS (funciones puras, sin red)."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from sahelsst.config import load_config, study_years
from sahelsst.data import cds


def test_study_years_period():
    years = study_years()
    assert years[0] == 1993 and years[-1] == 2016
    assert len(years) == 24


def test_c3s_request_structure():
    req = cds.build_c3s_request(
        "ecmwf", "51", ["sea_surface_temperature"], [1993],
        start_months=[3, 4, 5, 6], leadtimes=[1, 2, 3, 4, 5, 6],
        product_type="ensemble_mean", data_format="netcdf",
    )
    assert req["originating_centre"] == "ecmwf"
    assert req["system"] == "51"
    assert req["month"] == ["03", "04", "05", "06"]          # zero-padded
    assert req["leadtime_month"] == ["1", "2", "3", "4", "5", "6"]
    assert req["product_type"] == ["ensemble_mean"]
    assert "pressure_level" not in req                        # single-level
    # pressure variant lleva niveles
    reqp = cds.build_c3s_request(
        "ecmwf", "51", ["u_component_of_wind"], [1993],
        [6], [1], "ensemble_mean", "netcdf", pressure_levels=[200, 850],
    )
    assert reqp["pressure_level"] == ["200", "850"]


def test_c3s_jobs_cover_pool_and_years():
    cfg = load_config()
    jobs = cds.c3s_jobs(cfg)
    n_pool = len(cfg["forecast"]["pool"])
    n_years = len(study_years(cfg))
    # 2 niveles (single+pressure) x sistemas x años, MENOS los niveles vacíos (ninguno aquí).
    assert len(jobs) == 2 * n_pool * n_years
    assert all(j.source == "c3s" for j in jobs)
    assert all(j.out_path.suffix == ".nc" for j in jobs)


def test_ncep_drops_specific_humidity():
    cfg = load_config()
    jobs = cds.c3s_jobs(cfg)
    ncep_pl = [j for j in jobs if "ncep" in j.label and "pressure" in j.label]
    assert ncep_pl, "debería haber jobs de presión de NCEP"
    for j in ncep_pl:
        assert "specific_humidity" not in j.request["variable"]
        assert "omite specific_humidity" in j.note
    # otros centros SÍ la incluyen
    ecmwf_pl = [j for j in jobs if "ecmwf" in j.label and "pressure" in j.label]
    assert "specific_humidity" in ecmwf_pl[0].request["variable"]


def test_era5_jobs_levels_and_names():
    cfg = load_config()
    jobs = cds.era5_jobs(cfg)
    # q solo a 850; u/v a 200 y 850
    q = [j for j in jobs if "specific_humidity" in j.request["variable"]]
    u = [j for j in jobs if "u_component_of_wind" in j.request["variable"]]
    assert q and u
    assert all(j.request["pressure_level"] == ["850"] for j in q)
    assert all(j.request["pressure_level"] == ["200", "850"] for j in u)
    # el formulario exige time aunque sea media mensual
    assert all(j.request["time"] == ["00:00"] for j in jobs)
    assert all(j.request["product_type"] == ["monthly_averaged_reanalysis"] for j in jobs)
    # mslp es single-level (sin pressure_level)
    msl = [j for j in jobs if "mean_sea_level_pressure" in j.request["variable"]]
    assert msl and all("pressure_level" not in j.request for j in msl)


def test_era5_reference_toggle():
    cfg = load_config()
    base = cds.era5_jobs(cfg, include_reference=False)
    ref = cds.era5_jobs(cfg, include_reference=True)
    assert len(ref) > len(base)
    names = {v for j in ref for v in j.request["variable"]}
    assert "sea_surface_temperature" in names and "total_precipitation" in names
