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
    years = study_years()
    req = cds.build_c3s_request(
        "ecmwf", "51", "sea_surface_temperature", years,
        start_months=[3, 4, 5, 6], leadtimes=[1, 2, 3, 4, 5, 6],
        product_type="ensemble_mean", data_format="netcdf",
    )
    assert req["originating_centre"] == "ecmwf"
    assert req["system"] == "51"
    assert req["variable"] == ["sea_surface_temperature"]      # una variable
    assert req["year"][0] == "1993" and req["year"][-1] == "2016"  # todos los años
    assert req["month"] == ["03", "04", "05", "06"]            # zero-padded
    assert req["leadtime_month"] == ["1", "2", "3", "4", "5", "6"]
    assert req["product_type"] == ["ensemble_mean"]
    assert "pressure_level" not in req                          # single-level
    # variante pressure lleva UN nivel
    reqp = cds.build_c3s_request(
        "ecmwf", "51", "u_component_of_wind", years, [6], [1],
        "ensemble_mean", "netcdf", pressure_level=850,
    )
    assert reqp["pressure_level"] == ["850"]


def test_c3s_jobs_one_file_per_variable_level():
    cfg = load_config()
    jobs = cds.c3s_jobs(cfg)
    # por sistema: 3 single (sst,tp,msl) + 5 pressure (u/v@200,850 ; q@850) = 8; NCEP sin q = 7.
    n_ncep = sum(1 for e in cfg["forecast"]["pool"] if e["centre"] == "ncep")
    n_other = len(cfg["forecast"]["pool"]) - n_ncep
    assert len(jobs) == n_other * 8 + n_ncep * 7
    assert all(j.source == "c3s" for j in jobs)
    assert all(j.out_path.suffix == ".nc" for j in jobs)
    # cada job describe UNA variable
    assert all(len(j.request["variable"]) == 1 for j in jobs)


def test_ncep_drops_specific_humidity():
    cfg = load_config()
    jobs = cds.c3s_jobs(cfg)
    ncep = [j for j in jobs if "ncep" in j.label]
    assert ncep, "debería haber jobs de NCEP"
    assert not any("specific_humidity" in j.request["variable"] for j in ncep)
    assert not any(j.out_path.name.endswith("_q_850.nc") for j in ncep)
    # otros sistemas SÍ tienen q@850 (p.ej. ECMWF s51)
    ecmwf_q = [j for j in jobs if "ecmwf s51" in j.label and "q@850" in j.label]
    assert len(ecmwf_q) == 1


def test_c3s_filenames():
    cfg = load_config()
    jobs = cds.c3s_jobs(cfg)
    names = {j.out_path.name for j in jobs}
    assert "ecmwf_s51_sst.nc" in names
    assert "ecmwf_s51_u_200.nc" in names
    assert "ecmwf_s51_u_850.nc" in names
    assert "ecmwf_s51_q_850.nc" in names


def test_era5_jobs_levels_and_names():
    cfg = load_config()
    jobs = cds.era5_jobs(cfg)
    # core: msl(single) + u/v@{200,850} + q@850 = 6 ficheros, todos los años en cada uno
    assert len(jobs) == 6
    q = [j for j in jobs if "specific_humidity" in j.request["variable"]]
    u = [j for j in jobs if "u_component_of_wind" in j.request["variable"]]
    assert len(q) == 1 and q[0].request["pressure_level"] == ["850"]
    assert len(u) == 2 and {p for j in u for p in j.request["pressure_level"]} == {"200", "850"}
    assert all(j.request["time"] == ["00:00"] for j in jobs)
    assert all(j.request["product_type"] == ["monthly_averaged_reanalysis"] for j in jobs)
    assert all(j.request["year"][0] == "1993" and j.request["year"][-1] == "2016" for j in jobs)
    msl = [j for j in jobs if "mean_sea_level_pressure" in j.request["variable"]]
    assert len(msl) == 1 and "pressure_level" not in msl[0].request


def test_era5_reference_toggle():
    cfg = load_config()
    base = cds.era5_jobs(cfg, include_reference=False)
    ref = cds.era5_jobs(cfg, include_reference=True)
    assert len(ref) == len(base) + 2          # +sst +tp
    names = {v for j in ref for v in j.request["variable"]}
    assert "sea_surface_temperature" in names and "total_precipitation" in names
