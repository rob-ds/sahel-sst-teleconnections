#!/usr/bin/env python
"""EXPLORATORY — does the mean-state bias explain fidelity BEYOND SST skill?

Thesis to test (candidate Fig 8, SUPPORTING): the obvious chain is ACC_SST → fidelity. The question
is whether the MEAN-STATE BIAS (q̄, low-level wind, climatological flux convergence) adds ADDITIONAL
explanatory power after controlling for SST skill (partial correlation).

Per system×basin×lead (1–3): area-weighted bias (RMSE vs ERA5) of q̄₈₅₀, |V̄₈₅₀| and
mfc_clim=−∇·(q̄V̄) over the basin LOCAL box. Crossed with ACC_SST, mechanism fidelity (combined) and
footprint fidelity (m1_structure), together with their bootstrap CIs and the robustness flag
(ME.is_robust: mean_lo > 0) so that Fig 8 speaks the same visual language as Fig 7. Reports raw
corr, corr(ACC,fid) and PARTIAL corr(bias,fid | ACC) pooling the three leads per basin.

Also decomposes the mfc_clim bias (Held&Soden06/Seager10) into thermo `−∇·(V̄_obs·δq)` + dynamic
`−∇·(q̄_obs·δV)` + transient `−∇·(δV·δq)` (sum to δmfc exactly) → columns
b_mfc_thermo/dyn/trans + closure, feeding the decomposition matrix of the SUPPLEMENT
(scripts/26_meanstate_budget.py).

Usage:  conda run -n sahelsst python scripts/24_meanstate_bias.py
"""
from __future__ import annotations

import argparse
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
    """Load the mean state (ubar/vbar/qbar @850) of a system or of ERA5."""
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
    """Area-weighted (cos-lat) RMSE of (a−b) over the box."""
    a = _crop(a, box); b = _crop(b, box)
    a, b = xr.align(a, b, join="inner")
    diff = (a - b).transpose("lat", "lon").values
    w = np.cos(np.deg2rad(_crop(a, box)["lat"].values))[:, None] * np.ones_like(diff)
    m = np.isfinite(diff)
    return float(np.sqrt(np.nansum(w[m] * diff[m] ** 2) / np.nansum(w[m])))


def _mfc_clim(u, v, q):
    return -ME._divergence(q * u, q * v)


def _mfc_terms(m, e):
    """Linearised decomposition of the mean-state convergence bias (Held&Soden06/Seager10).

    With δq = q̄_mod − q̄_obs, δV = V̄_mod − V̄_obs, the mfc_clim bias splits EXACTLY
    (the product q̄V̄ is bilinear) into three fields that sum to δ[−∇·(q̄V̄)]:
        thermo     = −∇·(V̄_obs · δq)    (mean humidity bias; advected by the observed mean wind)
        dynamic    = −∇·(q̄_obs · δV)    (mean wind bias; on the observed mean humidity)
        transient  = −∇·(δV · δq)        (2nd order; must be small → validates the linearisation)
    Returns (thermo, dynamic, transient) as (lat, lon) fields.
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
    """Partial correlation of x,y controlling for z."""
    x, y, z = map(np.asarray, (x, y, z))
    rxy = np.corrcoef(x, y)[0, 1]; rxz = np.corrcoef(x, z)[0, 1]; ryz = np.corrcoef(y, z)[0, 1]
    d = np.sqrt((1 - rxz ** 2) * (1 - ryz ** 2))
    return (rxy - rxz * ryz) / d if d > 0 else np.nan


def main() -> int:
    argparse.ArgumentParser(description=__doc__,
                            formatter_class=argparse.RawDescriptionHelpFormatter).parse_args()
    cfg = C.load_config()
    proc = C.data_dir("processed", cfg)
    mdir = C.data_dir("interim", cfg) / "metrics"
    met = {(r["system"], r["basin"], r["lead"]): r
           for r in csv.DictReader(open(mdir / "metrics.csv"))}
    comb = ME.combined_mechanism(cfg, detrend=False)
    # bootstrap CI (Fig 7 visual language): combined mechanism and footprint (m1_structure)
    bmech = {(r["system"], r["basin"], r["lead"]): r
             for r in csv.DictReader(open(mdir / "mechanism_boot_combined.csv"))}
    bfoot = {(r["system"], r["basin"], r["lead"]): r
             for r in csv.DictReader(open(mdir / "bootstrap.csv"))}
    ME.check_join(set(met) & set(comb), {"metrics": met, "mechanism": comb},
                  label="24 metrics x mechanism")
    ME.check_coverage(set(met) & set(comb), bmech, label="24 CI lookup",
                      name="mechanism_boot_combined")
    ME.check_coverage(set(met) & set(comb), bfoot, label="24 CI lookup", name="bootstrap")

    e = {v: _ms(proc, "era5", v, 1) for v in ("ubar", "vbar", "qbar")}  # ERA5 clim (no lead)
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
            thermo_f, dyn_f, trans_f = _mfc_terms(m, e)   # linearised contributions of the mfc bias
            for b in BASINS:
                k = (s, b, str(lead))
                if k not in met or k not in comb:
                    continue
                box = ME._sector(cfg, b, local=True)[0]
                try:
                    b_q = _wrmse(m["qbar"], e["qbar"], box)
                    # wind bias: RMSE of the magnitude of the bias vector
                    spd_bias = np.hypot(*[d.transpose("lat", "lon") for d in wind_bias_mag])
                    b_wind = _wrmse(spd_bias, xr.zeros_like(spd_bias), box)
                    b_mfc = _wrmse(m_mfc, e_mfc, box)
                    # area-weighted amplitude (RMS vs 0) of each linearised contribution
                    b_mfc_thermo = _wrmse(thermo_f, xr.zeros_like(thermo_f), box)
                    b_mfc_dyn = _wrmse(dyn_f, xr.zeros_like(dyn_f), box)
                    b_mfc_trans = _wrmse(trans_f, xr.zeros_like(trans_f), box)
                    # closure: thermo+dynamic+transient must reconstruct δmfc (≈0)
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

    # dump to CSV (reused by scripts/25_meanstate_bias_map.py)
    out = mdir / "meanstate_bias.csv"
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=[
            "system", "basin", "lead", "acc", "mech", "fp", "b_q", "b_wind", "b_mfc",
            "b_mfc_thermo", "b_mfc_dyn", "b_mfc_trans", "mfc_closure",
            "mech_lo", "mech_hi", "mech_robust", "fp_lo", "fp_hi", "acc_passes"])
        w.writeheader(); w.writerows(rec)
    print(f"-> {out}")

    # closure of the linearisation: thermo+dynamic+transient rebuilds δmfc (must be ~0 vs b_mfc)
    if rec:
        cl = max(r["mfc_closure"] / r["b_mfc"] for r in rec if r["b_mfc"] > 0)
        tr = np.median([r["b_mfc_trans"] / r["b_mfc"] for r in rec if r["b_mfc"] > 0])
        print(f"   max closure (residual/δmfc) = {cl:.1e}   |  median transient = {tr:.0%} of δmfc")

    print(f"\nn records: {len(rec)}  (systems with mean state × basins × leads {LEADS})\n")
    biases = [("b_q", "q̄850 bias"), ("b_wind", "|V̄850| bias"), ("b_mfc", "mfc_clim bias"),
              ("b_mfc_thermo", "mfc thermo δq̄"), ("b_mfc_dyn", "mfc dyn δV̄")]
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
            print(f"  [{fl}]  corr(ACC_SST, fid) = {r_af:+.2f}   (the obvious chain)")
            for bk, bl in biases:
                x = [r[bk] for r in sub]
                r_bf = np.corrcoef(x, y)[0, 1]
                pr = _pcorr(x, y, acc)
                flag = "  <-- beyond ACC" if abs(pr) >= 0.3 and abs(pr) >= abs(r_bf) * 0.6 else ""
                print(f"      {bl:14s}: corr={r_bf:+.2f}  partial|ACC={pr:+.2f}{flag}")
        print()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
