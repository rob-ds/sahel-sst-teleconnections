#!/usr/bin/env python
"""Coeficientes de expansión U, V (modo 1) por celda — obs y cada sistema×cuenca×lead.

La MCA persistió patrones (homog SST, footprint) y escalares (scf, rUV), pero NO las series
temporales de los coeficientes de expansión U (SST) y V (precip). Aquí se recomputan con la misma
maquinaria (`_cell_fields` + `_uv_mode1`, signo anclado al índice de SST de cuenca) y se persisten.
Alimentan: F5 (col 3, espejo de F2 para los sistemas) y el suplementario (modos por sistema y lag).

Persiste:  interim/mca/mca_expansion{,_detrend}.nc  con u(cell, year), v(cell, year).
celda = obs_{cuenca}  |  {sistema}_{cuenca}_lead{L}.

Uso:  conda run -n sahelsst python scripts/23_mca_expansion.py
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import xarray as xr

from sahelsst import config as C
from sahelsst.analysis import screening as SC
from sahelsst.analysis import mca_teleconnection as MT
from sahelsst.core import masking as MK

BASINS = ("PAC", "ATL", "MED")
LEADS = (1, 2, 3)


def _uv(sst_da, pcp_da, cfg, basin, detrend):
    d = MT._cell_fields(sst_da, pcp_da, cfg, basin, detrend=detrend)
    y, _ = MK.drop_nan_columns(d["y_box"].values)
    z, _ = MK.drop_nan_columns(d["z_box"].values)
    u, v = MT._uv_mode1(y, z, d["sidx"].values)
    yrs = np.asarray(d["years"])
    return (xr.DataArray(u, coords={"year": yrs}, dims="year"),
            xr.DataArray(v, coords={"year": yrs}, dims="year"))


def _run(cfg, detrend):
    suffix = "_detrend" if detrend else ""
    sst_obs = SC.load_obs_sst(cfg); pcp_obs = MT.load_obs_precip(cfg)
    systems = SC.list_systems(cfg)
    us, vs, cells = [], [], []

    for b in BASINS:
        u, v = _uv(sst_obs, pcp_obs, cfg, b, detrend)
        us.append(u); vs.append(v); cells.append(f"obs_{b}")

    for s in systems:
        for L in LEADS:
            try:
                sst_s = SC.load_sst(s, L, cfg); pcp_s = MT.load_precip(s, L, cfg)
            except Exception as e:
                print(f"  [skip load] {s} L{L}: {e}"); continue
            for b in BASINS:
                try:
                    u, v = _uv(sst_s, pcp_s, cfg, b, detrend)
                    us.append(u); vs.append(v); cells.append(f"{s}_{b}_lead{L}")
                except Exception as e:
                    print(f"  [skip] {s} {b} L{L}: {e}")

    U = xr.concat(us, dim="cell").assign_coords(cell=cells)
    V = xr.concat(vs, dim="cell").assign_coords(cell=cells)
    ds = xr.Dataset({"u": U, "v": V})
    out = C.data_dir("interim", cfg) / "mca" / f"mca_expansion{suffix}.nc"
    out.parent.mkdir(parents=True, exist_ok=True)
    ds.to_netcdf(out)
    print(f"OK -> {out}  ({len(cells)} celdas, years={U.year.size})")


def main() -> int:
    cfg = C.load_config()
    for detrend in (False, True):
        _run(cfg, detrend)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
