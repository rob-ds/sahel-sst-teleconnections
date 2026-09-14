#!/usr/bin/env python
"""EXPLORATORIO — ¿el sesgo de estado medio explica la fidelidad MÁS ALLÁ del skill SST?

Tesis a contrastar (Fig 8 candidata, de APOYO): la cadena obvia es ACC_SST → fidelidad. La pregunta
es si el SESGO DE ESTADO MEDIO (q̄, viento de bajo nivel, convergencia climatológica del flujo)
aporta poder explicativo ADICIONAL tras controlar por el skill SST (correlación parcial).

Por sistema×cuenca×lead (1–3): sesgo área-pesado (RMSE vs ERA5) de q̄₈₅₀, |V̄₈₅₀| y mfc_clim=−∇·(q̄V̄)
sobre la caja LOCAL de la cuenca. Se cruza con ACC_SST, fidelidad de mecanismo (combinada) y de
footprint (m1_structure), junto con sus IC bootstrap y el flag de robustez (ME.is_robust: mean_lo > 0) para
que la Fig 8 hable el mismo lenguaje visual que la Fig 7. Reporta corr cruda, corr(ACC,fid) y corr
PARCIAL(sesgo,fid | ACC) agrupando los tres leads por cuenca.

Además descompone el sesgo de mfc_clim (Held&Soden06/Seager10) en termo `−∇·(V̄_obs·δq)` + dinámico
`−∇·(q̄_obs·δV)` + transitorio `−∇·(δV·δq)` (suman δmfc exactamente) → columnas b_mfc_thermo/dyn/trans
+ cierre, que alimentan la matriz de descomposición del SUPLEMENTARIO (scripts/26_fig8supp_budget.py).

Uso:  conda run -n sahelsst python scripts/24_meanstate_bias.py
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import xarray as xr

from sahelsst import config as C
from sahelsst.analysis import screening as SC
from sahelsst.analysis import mechanism as ME

BASINS = ("PAC", "ATL", "MED")
LEADS = (1, 2, 3)


def _ms(proc, tag, var, lead):
    """Carga el estado medio (ubar/vbar/qbar @850) de un sistema o de ERA5."""
    if tag == "era5":
        p = proc / "era5" / f"era5_{var}_850.nc"
    else:
        # NorCPM1 lives in its own processed/ subdirectory, as in the other loaders
        p = proc / ("norcpm1" if tag == "norcpm1" else "c3s") / f"{tag}_{var}_850_lead{lead}.nc"
    return xr.open_dataset(p)[var].squeeze(drop=True)


def _crop(da, box):
    lo0, lo1, la0, la1 = box
    da = da.sortby("lat").sortby("lon")
    return da.sel(lon=slice(lo0, lo1), lat=slice(la0, la1))


def _wrmse(a, b, box):
    """RMSE área-pesado (cos-lat) de (a−b) sobre la caja."""
    a = _crop(a, box); b = _crop(b, box)
    a, b = xr.align(a, b, join="inner")
    diff = (a - b).transpose("lat", "lon").values
    w = np.cos(np.deg2rad(_crop(a, box)["lat"].values))[:, None] * np.ones_like(diff)
    m = np.isfinite(diff)
    return float(np.sqrt(np.nansum(w[m] * diff[m] ** 2) / np.nansum(w[m])))


def _mfc_clim(u, v, q):
    return -ME._divergence(q * u, q * v)


def _mfc_terms(m, e):
    """Descomposición linealizada del sesgo de convergencia del estado medio (Held&Soden06/Seager10).

    Con δq = q̄_mod − q̄_obs, δV = V̄_mod − V̄_obs, el sesgo de mfc_clim se parte EXACTAMENTE
    (el producto q̄V̄ es bilineal) en tres campos que suman δ[−∇·(q̄V̄)]:
        termo      = −∇·(V̄_obs · δq)    (sesgo de humedad media; el viento medio observado la advecta)
        dinámico   = −∇·(q̄_obs · δV)    (sesgo de viento medio; sobre la humedad media observada)
        transitorio= −∇·(δV · δq)        (2º orden; debe ser pequeño → valida la linealización)
    Devuelve (termo, dinámico, transitorio) como campos (lat, lon).
    """
    eu, mu = xr.align(e["ubar"], m["ubar"], join="inner")
    ev, mv = xr.align(e["vbar"], m["vbar"], join="inner")
    eq, mq = xr.align(e["qbar"], m["qbar"], join="inner")
    du, dv, dq = mu - eu, mv - ev, mq - eq
    thermo = -ME._divergence(eu * dq, ev * dq)
    dyn = -ME._divergence(eq * du, eq * dv)
    trans = -ME._divergence(du * dq, dv * dq)
    return thermo, dyn, trans


def _pcorr(x, y, z):
    """Correlación parcial de x,y controlando z."""
    x, y, z = map(np.asarray, (x, y, z))
    rxy = np.corrcoef(x, y)[0, 1]; rxz = np.corrcoef(x, z)[0, 1]; ryz = np.corrcoef(y, z)[0, 1]
    d = np.sqrt((1 - rxz ** 2) * (1 - ryz ** 2))
    return (rxy - rxz * ryz) / d if d > 0 else np.nan


def main() -> int:
    cfg = C.load_config()
    proc = C.data_dir("processed", cfg)
    mdir = C.data_dir("interim", cfg) / "metrics"
    met = {(r["system"], r["basin"], r["lead"]): r
           for r in csv.DictReader(open(mdir / "metrics.csv"))}
    comb = ME.combined_mechanism(cfg, detrend=False)
    # IC bootstrap (lenguaje visual Fig 7): mecanismo combinado y footprint (m1_structure)
    bmech = {(r["system"], r["basin"], r["lead"]): r
             for r in csv.DictReader(open(mdir / "mechanism_boot_combined.csv"))}
    bfoot = {(r["system"], r["basin"], r["lead"]): r
             for r in csv.DictReader(open(mdir / "bootstrap.csv"))}
    ME.check_join(set(met) & set(comb), {"metrics": met, "mechanism": comb},
                  label="24 metrics x mechanism")
    ME.check_coverage(set(met) & set(comb), bmech, label="24 CI lookup",
                      name="mechanism_boot_combined")
    ME.check_coverage(set(met) & set(comb), bfoot, label="24 CI lookup", name="bootstrap")

    e = {v: _ms(proc, "era5", v, 1) for v in ("ubar", "vbar", "qbar")}  # clim ERA5 (sin lead)
    e_mfc = _mfc_clim(e["ubar"], e["vbar"], e["qbar"])
    systems = SC.list_systems(cfg)

    rec = []   # dicts: system, basin, lead, acc, mech, fp, b_*, *_lo/hi, *_robust
    for s in systems:
        for lead in LEADS:
            try:
                m = {v: _ms(proc, s, v, lead) for v in ("ubar", "vbar", "qbar")}
            except FileNotFoundError as exc:
                print(f"  [warning] {s} L{lead}: mean-state file not found, cell skipped ({exc})")
                continue
            m_mfc = _mfc_clim(m["ubar"], m["vbar"], m["qbar"])
            wind_bias_mag = (m["ubar"] - e["ubar"]), (m["vbar"] - e["vbar"])
            thermo_f, dyn_f, trans_f = _mfc_terms(m, e)   # contribuciones linealizadas del sesgo mfc
            for b in BASINS:
                k = (s, b, str(lead))
                if k not in met or k not in comb:
                    continue
                box = ME._sector(cfg, b, local=True)[0]
                try:
                    b_q = _wrmse(m["qbar"], e["qbar"], box)
                    # sesgo de viento: RMSE de la magnitud del vector de sesgo
                    spd_bias = np.hypot(*[d.transpose("lat", "lon") for d in wind_bias_mag])
                    b_wind = _wrmse(spd_bias, xr.zeros_like(spd_bias), box)
                    b_mfc = _wrmse(m_mfc, e_mfc, box)
                    # amplitud área-pesada (RMS vs 0) de cada contribución linealizada
                    b_mfc_thermo = _wrmse(thermo_f, xr.zeros_like(thermo_f), box)
                    b_mfc_dyn = _wrmse(dyn_f, xr.zeros_like(dyn_f), box)
                    b_mfc_trans = _wrmse(trans_f, xr.zeros_like(trans_f), box)
                    # cierre: termo+dinámico+transitorio debe reconstruir δmfc (≈0)
                    closure = _wrmse(thermo_f + dyn_f + trans_f, m_mfc - e_mfc, box)
                except Exception as exc:  # noqa: BLE001
                    print(f"  [skip] {s} {b} L{lead}: {exc}"); continue
                bm, bf = bmech.get(k), bfoot.get(k)
                rec.append(dict(
                    system=s, basin=b, lead=lead, acc=float(met[k]["acc_index"]),
                    mech=comb[k]["mean"], fp=float(met[k]["m1_structure"]),
                    b_q=b_q, b_wind=b_wind, b_mfc=b_mfc,
                    b_mfc_thermo=b_mfc_thermo, b_mfc_dyn=b_mfc_dyn, b_mfc_trans=b_mfc_trans,
                    mfc_closure=closure,
                    mech_lo=float(bm["mean_lo"]) if bm else "",
                    mech_hi=float(bm["mean_hi"]) if bm else "",
                    mech_robust=int(ME.is_robust(bm["mean_lo"])) if bm else 0,
                    fp_lo=float(bf["m1_structure_lo"]) if bf else "",
                    fp_hi=float(bf["m1_structure_hi"]) if bf else "",
                    acc_passes=met[k]["acc_passes"]))

    # volcado a CSV (lo reutiliza scripts/25_fig8_meanstate_bias.py)
    out = mdir / "meanstate_bias.csv"
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=[
            "system", "basin", "lead", "acc", "mech", "fp", "b_q", "b_wind", "b_mfc",
            "b_mfc_thermo", "b_mfc_dyn", "b_mfc_trans", "mfc_closure",
            "mech_lo", "mech_hi", "mech_robust", "fp_lo", "fp_hi", "acc_passes"])
        w.writeheader(); w.writerows(rec)
    print(f"-> {out}")

    # cierre de la linealización: termo+dinámico+transitorio reconstruye δmfc (debe ser ~0 vs b_mfc)
    if rec:
        cl = max(r["mfc_closure"] / r["b_mfc"] for r in rec if r["b_mfc"] > 0)
        tr = np.median([r["b_mfc_trans"] / r["b_mfc"] for r in rec if r["b_mfc"] > 0])
        print(f"   cierre máx (residual/δmfc) = {cl:.1e}   |  transitorio mediano = {tr:.0%} de δmfc")

    print(f"\nn registros: {len(rec)}  (sistemas con estado medio × cuencas × leads {LEADS})\n")
    biases = [("b_q", "q̄850 bias"), ("b_wind", "|V̄850| bias"), ("b_mfc", "mfc_clim bias"),
              ("b_mfc_thermo", "mfc termo δq̄"), ("b_mfc_dyn", "mfc dinám δV̄")]
    fids = [("mech", "mech fidelity"), ("fp", "footprint m1_structure")]

    for scope in ("POOLED", "PAC", "ATL", "MED"):
        sub = rec if scope == "POOLED" else [r for r in rec if r["basin"] == scope]
        if len(sub) < 4:
            continue
        acc = [r["acc"] for r in sub]
        print(f"===== {scope}  (n={len(sub)}) =====")
        for fk, fl in fids:
            y = [r[fk] for r in sub]
            r_af = np.corrcoef(acc, y)[0, 1]
            print(f"  [{fl}]  corr(ACC_SST, fid) = {r_af:+.2f}   (la cadena obvia)")
            for bk, bl in biases:
                x = [r[bk] for r in sub]
                r_bf = np.corrcoef(x, y)[0, 1]
                pr = _pcorr(x, y, acc)
                flag = "  <-- aporta más allá de ACC" if abs(pr) >= 0.3 and abs(pr) >= abs(r_bf) * 0.6 else ""
                print(f"      {bl:14s}: corr={r_bf:+.2f}  parcial|ACC={pr:+.2f}{flag}")
        print()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
