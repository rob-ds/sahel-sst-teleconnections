#!/usr/bin/env python
"""Results 3.7 — RESPONSE-CONDITIONED rainfall skill (a2) y su lazo con la mechanism fidelity.

Cierra el lazo predictor–mechanism–response: ¿la fidelity del mecanismo gobierna la skill temporal
de LLUVIA del Sahel? Definición PRIMARIA = a2 (proyección estricta, Opción A):

  acc_a2(cell) = corr_t( S_sys , V_obs )                              [24 años, 1993-2016]
    S_sys = precip del sistema proyectada sobre el FARO OBSERVADO (precip-obs regresada sobre
            U_obs), restringida a la caja Sahel [-15,15,10,18], ponderada cos(lat).
    V_obs = coef. de expansión de precip del modo-1 (GPCC).

Mirror EXACTO de `mca_teleconnection.bootstrap_fidelity`: misma prep (`_cell_fields`), mismo
`_uv_mode1`, mismos *common points* obs∩sistema y misma máscara `in_sahel`. NO se reinventa prep.
La referencia es irrelevante: corr(S, V_obs) == corr(S, O_obs) (auto-proyección obs), MAE 0.000.

Lazo: corr(fidelity, acc_a2) cruda y PARCIAL controlando por ACC-SST (= `acc_index`, NO se toca),
por cuenca y pooled; pooled-within (demeaned por cuenca) descarta Simpson. Contribuciones únicas
fid|sst y sst|fid (las barras de la figura). Robustez = own-mode (a) y detrend.

INCERTIDUMBRE — eje de remuestreo (justificado): el estimando es una correlación ENTRE CELDAS
(sistema×lead), no la métrica de una celda; y los 3 leads de un sistema NO son independientes. Por
eso el IC95 sale de un CLUSTER-BOOTSTRAP sobre SISTEMAS (remuestreo los 15/14 sistemas con
reemplazo, manteniendo juntas sus celdas), n=1000, seed=0. Captura la dispersión entre sistemas,
que es la población a la que generalizamos. (El bootstrap de años de bootstrap_fidelity daría IC de
UNA celda — eje equivocado para una correlación cross-cell.)

Salidas (data/interim/metrics/):
  acc_a2.csv, acc_a2_detrend.csv          — per-cell (system,basin,lead,acc_a2,acc_a2_self,n_sahel)
  a2_skill_link.csv                       — r, r_partial, IC95, p + contribuciones únicas (todas
                                            las particiones: primary / sample-3.5 / detrend)

Uso:  conda run -n sahelsst python scripts/29_rain_skill_a2.py
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import pandas as pd
from scipy import stats

from sahelsst import config as C
from sahelsst.analysis import mechanism as ME
from sahelsst.analysis import screening as SC
from sahelsst.analysis import mca_teleconnection as MT
from sahelsst.core import masking as MK

BASINS = ("PAC", "ATL", "MED")
LEADS = (1, 2, 3)
N_BOOT = 1000
SEED = 0


# --------------------------------------------------------------------------- #
# a2: proyección de la precip del sistema sobre el faro observado (Sahel)
# --------------------------------------------------------------------------- #
def _a2_cell(sys_zreg, obsf, cfg):
    """corr(S, V_obs) y corr(S, O_obs). `obsf` y `sys_zreg` ya alineados en años."""
    yo_v, _ = MK.drop_nan_columns(obsf["y_box"].values)
    zo_v, _ = MK.drop_nan_columns(obsf["z_box"].values)
    uo, vo = MT._uv_mode1(yo_v, zo_v, obsf["sidx"].values)         # U_obs (faro) y V_obs (ref)

    zr_o = obsf["zreg"]
    common = np.isfinite(zr_o.values).all(0) & np.isfinite(sys_zreg.values).all(0)
    zr_o_v = zr_o.values[:, common]; zr_s_v = sys_zreg.values[:, common]
    lat = zr_o["lat"].values[common]; lon = zr_o["lon"].values[common]

    fp_o = MT._slopes_np(uo, zr_o_v)                               # faro obs sobre common points
    cos = np.cos(np.deg2rad(lat))
    sah = cfg["regions"]["SAHEL"]["box"]
    in_s = (lon >= sah[0]) & (lon <= sah[1]) & (lat >= sah[2]) & (lat <= sah[3])

    proj_w = (cos * fp_o)[in_s]
    S = zr_s_v[:, in_s] @ proj_w
    O = zr_o_v[:, in_s] @ proj_w
    return float(np.corrcoef(S, vo)[0, 1]), float(np.corrcoef(S, O)[0, 1]), int(in_s.sum())


def compute_a2(cfg, detrend):
    sst_obs = SC.load_obs_sst(cfg); pcp_obs = MT.load_obs_precip(cfg)
    sahel_spec = SC.basin_spec(cfg, "SAHEL")  # noqa: F841 (zreg viene de _cell_fields)
    obs_cells = {b: MT._cell_fields(sst_obs, pcp_obs, cfg, b, detrend=detrend) for b in BASINS}
    rows = []
    for s in SC.list_systems(cfg):
        for L in LEADS:
            try:
                pcp_s = MT.load_precip(s, L, cfg); sst_s = SC.load_sst(s, L, cfg)
            except Exception as e:
                print(f"  [skip load] {s} L{L}: {e}"); continue
            for b in BASINS:
                try:
                    sysf = MT._cell_fields(sst_s, pcp_s, cfg, b, detrend=detrend)
                    yrs = np.intersect1d(obs_cells[b]["years"], sysf["years"])
                    obsf = {k: obs_cells[b][k].sel(year=yrs)
                            for k in ("y_box", "z_box", "zreg", "sidx")}
                    acc, acc_self, nsah = _a2_cell(sysf["zreg"].sel(year=yrs), obsf, cfg)
                    rows.append(dict(system=s, basin=b, lead=L, acc_a2=acc,
                                     acc_a2_self=acc_self, n_sahel=nsah))
                except Exception as e:
                    print(f"  [skip] {s} {b} L{L}: {type(e).__name__}: {e}")
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- #
# fidelity (media large+local, NO se redefine) + acc_sst (acc_index, NO se toca)
# --------------------------------------------------------------------------- #
def load_link_table(cfg, detrend):
    base = C.data_dir("interim", cfg) / "metrics"
    suf = "_detrend" if detrend else ""
    met = pd.read_csv(base / f"metrics{suf}.csv")[
        ["system", "basin", "lead", "acc_index"]]
    large = pd.read_csv(base / f"mechanism{suf}.csv")[
        ["system", "basin", "lead", "mech_congruence"]].rename(columns={"mech_congruence": "large"})
    local = pd.read_csv(base / f"mechanism_local{suf}.csv")[
        ["system", "basin", "lead", "mfc850_congr"]].rename(columns={"mfc850_congr": "local"})
    fid = large.merge(local, on=["system", "basin", "lead"], how="inner")
    ME.check_join(fid, {f"mechanism{suf}": large, f"mechanism_local{suf}": local},
                  label=f"29 large x local{suf}")
    fid["fidelity"] = fid[["large", "local"]].mean(axis=1)
    return met, fid[["system", "basin", "lead", "fidelity"]]


# --------------------------------------------------------------------------- #
# estadística: correlación parcial y p
# --------------------------------------------------------------------------- #
def _pcorr(x, y, z):
    """r_xy.z (parcial controlando z)."""
    x, y, z = map(np.asarray, (x, y, z))
    ok = np.isfinite(x) & np.isfinite(y) & np.isfinite(z)
    x, y, z = x[ok], y[ok], z[ok]
    if len(x) < 5:
        return np.nan
    rxy = np.corrcoef(x, y)[0, 1]; rxz = np.corrcoef(x, z)[0, 1]; ryz = np.corrcoef(y, z)[0, 1]
    den = np.sqrt((1 - rxz**2) * (1 - ryz**2))
    return (rxy - rxz * ryz) / den if den > 0 else np.nan


def _p_partial(r, n):
    if not np.isfinite(r) or n < 5:
        return np.nan
    t = r * np.sqrt((n - 3) / max(1 - r**2, 1e-12))
    return float(2 * stats.t.sf(abs(t), n - 3))


# columnas que el estadístico necesita: una fila sin las tres NO entra en ningún cálculo
STAT_COLS = ["fidelity", "skill", "acc_index"]


def complete_cases(d):
    """Filas que REALMENTE entran en el estadístico (las tres columnas presentes).

    Único sitio donde se define ese filtro: `_stats_on` lo aplica para calcular, y
    `cluster_bootstrap` para construir la lista de clusters, de modo que la población
    remuestreada es exactamente la población analizada. Sin esto, un sistema sin fidelity
    (NCEP: no tiene q850) formaría un cluster fantasma que aporta 0 filas al estadístico
    pero sí consume una de las extracciones del bootstrap, ensanchando el IC.
    """
    return d.dropna(subset=STAT_COLS)


def _stats_on(d, within=False):
    """Dict de estadísticos sobre un dataframe `d` (cols fidelity, skill, acc_index)."""
    dd = complete_cases(d).copy()
    if within:
        for c in ("fidelity", "skill", "acc_index"):
            dd[c] = dd[c] - dd.groupby("basin")[c].transform("mean")
    n = len(dd)
    if n < 5:
        return dict(n=n, r_raw=np.nan, r_part=np.nan, fid_g_sst=np.nan, sst_g_fid=np.nan)
    r_raw = np.corrcoef(dd.fidelity, dd.skill)[0, 1]
    return dict(n=n,
                r_raw=r_raw,
                r_part=_pcorr(dd.fidelity, dd.skill, dd.acc_index),
                fid_g_sst=_pcorr(dd.fidelity, dd.skill, dd.acc_index),
                sst_g_fid=_pcorr(dd.acc_index, dd.skill, dd.fidelity))


def cluster_bootstrap(d, within=False, n_boot=N_BOOT, seed=SEED, cluster_key=None):
    """IC95 por cluster-bootstrap sobre SISTEMAS (mantiene juntas las celdas de cada sistema).

    Los clusters salen de `complete_cases(d)`: solo se remuestrean los sistemas que aportan
    filas al estadístico (ver esa función). El estimador puntual no cambia — `_stats_on` ya
    descartaba esas filas —; solo el IC, que deja de perder extracciones en un cluster vacío.

    `cluster_key` (callable sistema -> etiqueta) permite ENGROSAR la unidad remuestreada sin
    tocar a quien llama; None (por defecto) remuestrea por sistema.
    `sahelsst.systems.centre` remuestrea por CENTRO (chequeo de robustez: dos versiones del
    mismo centro comparten código y sesgos, no son extracciones independientes).
    """
    d = complete_cases(d)
    lab = d.system if cluster_key is None else d.system.map(cluster_key)
    systems = np.array(sorted(lab.unique()))
    groups = {s: d[(lab == s).values] for s in systems}
    rng = np.random.default_rng(seed)
    keys = ("r_part", "fid_g_sst", "sst_g_fid")
    acc = {k: np.full(n_boot, np.nan) for k in keys}
    for it in range(n_boot):
        pick = rng.choice(systems, size=len(systems), replace=True)
        boot = pd.concat([groups[s] for s in pick], ignore_index=True)
        st = _stats_on(boot, within=within)
        for k in keys:
            acc[k][it] = st[k]
    out = {}
    for k in keys:
        v = acc[k][np.isfinite(acc[k])]
        out[k] = (np.nanpercentile(v, 2.5), np.nanpercentile(v, 97.5)) if len(v) else (np.nan, np.nan)
    return out


def analyse(df_skill, met, fid, skillcol, label, partitions, tag=""):
    """df_skill tiene `skillcol`; renombra a 'skill' y corre todas las particiones/cuencas."""
    d0 = df_skill.rename(columns={skillcol: "skill"}).merge(
        met, on=["system", "basin", "lead"], how="left").merge(
        fid, on=["system", "basin", "lead"], how="left")
    # _stats_on drops rows lacking skill/acc_index/fidelity: that is the effective inner join
    ME.check_join(d0.dropna(subset=["skill", "acc_index", "fidelity"]),
                  {skillcol: df_skill, "metrics": met, "fidelity": fid},
                  label=f"29 {label}{' ' + tag if tag else ''} skill x metrics x fidelity")
    recs = []
    for part_name, dpart in partitions(d0):
        for scope in list(BASINS) + ["POOLED", "POOLED-w"]:
            within = scope == "POOLED-w"
            d = dpart if scope in ("POOLED", "POOLED-w") else dpart[dpart.basin == scope]
            st = _stats_on(d, within=within)
            ci = cluster_bootstrap(d, within=within)
            n_clusters = complete_cases(d).system.nunique()
            if st["n"] == 45:          # partición de 45 celdas = 15 sistemas x 3 leads
                assert n_clusters == 15, (
                    f"{label}/{part_name}/{scope}: {n_clusters} clusters for 45 cells")
            recs.append(dict(
                metric=label, partition=part_name, scope=scope, n=st["n"],
                n_clusters=n_clusters,
                r_raw=st["r_raw"], r_part=st["r_part"], p_part=_p_partial(st["r_part"], st["n"]),
                r_part_lo=ci["r_part"][0], r_part_hi=ci["r_part"][1],
                fid_g_sst=st["fid_g_sst"], fid_g_sst_lo=ci["fid_g_sst"][0], fid_g_sst_hi=ci["fid_g_sst"][1],
                sst_g_fid=st["sst_g_fid"], sst_g_fid_lo=ci["sst_g_fid"][0], sst_g_fid_hi=ci["sst_g_fid"][1],
            ))
    return pd.DataFrame(recs)


def main() -> int:
    cfg = C.load_config()
    outdir = C.data_dir("interim", cfg) / "metrics"
    outdir.mkdir(parents=True, exist_ok=True)

    # --- 1. per-cell a2 (primary + detrend), determinista ---
    a2 = {}
    for dt in (False, True):
        suf = "_detrend" if dt else ""
        df = compute_a2(cfg, dt)
        df.to_csv(outdir / f"acc_a2{suf}.csv", index=False)
        a2[dt] = df
        print(f"OK -> acc_a2{suf}.csv  ({len(df)} celdas, n_sahel={df.n_sahel.iloc[0]})")

    met0, fid0 = load_link_table(cfg, False)
    metd, fidd = load_link_table(cfg, True)
    # own-mode (a) desde mca_expansion (robustez, misma dirección)
    own = _own_mode_acc(cfg)

    def parts_primary(d):
        yield "primary-45", d
        yield "sample3.5-42", d[d.system != "norcpm1"]

    tables = []
    tables.append(analyse(a2[False], met0, fid0, "acc_a2", "a2", parts_primary))
    tables.append(analyse(a2[True], metd, fidd, "acc_a2", "a2",
                          lambda d: [("detrend-45", d)], tag="detrend"))
    tables.append(analyse(own, met0, fid0, "acc_own", "a_own", parts_primary))

    res = pd.concat(tables, ignore_index=True)
    res.to_csv(outdir / "a2_skill_link.csv", index=False)
    print(f"OK -> a2_skill_link.csv  ({len(res)} filas)")
    _print_report(res)
    return 0


def _own_mode_acc(cfg):
    """(a) own-mode: corr(V_sys, V_obs) desde mca_expansion.nc — robustez."""
    import re
    ds = __import__("xarray").open_dataset(C.data_dir("interim", cfg) / "mca" / "mca_expansion.nc")
    v = ds["v"]; cells = [str(c) for c in ds.cell.values]
    vobs = {b: v.sel(cell=f"obs_{b}").values for b in BASINS}
    rows = []
    for c in cells:
        m = re.match(r"(.+)_(PAC|ATL|MED)_lead(\d)$", c)
        if not m:
            continue
        vs = v.sel(cell=c).values; b = m.group(2)
        ok = np.isfinite(vs) & np.isfinite(vobs[b])
        rows.append(dict(system=m.group(1), basin=b, lead=int(m.group(3)),
                         acc_own=float(np.corrcoef(vs[ok], vobs[b][ok])[0, 1])))
    return pd.DataFrame(rows)


def _print_report(res):
    for (metric, part), g in res.groupby(["metric", "partition"], sort=False):
        print(f"\n=== {metric} / {part} ===")
        print(f"{'scope':<9}{'n':>4}{'clus':>5} {'r_raw':>7} {'r_part':>7} {'[IC95]':>16} "
              f"{'p':>8}  {'fid|sst':>8}{'[IC95]':>16}  {'sst|fid':>8}{'[IC95]':>16}")
        for _, r in g.iterrows():
            print(f"{r.scope:<9}{int(r.n):>4}{int(r.n_clusters):>5} {r.r_raw:>7.3f} "
                  f"{r.r_part:>7.3f} "
                  f"[{r.r_part_lo:>6.3f},{r.r_part_hi:>6.3f}] {r.p_part:>8.4f}  "
                  f"{r.fid_g_sst:>8.3f}[{r.fid_g_sst_lo:>6.3f},{r.fid_g_sst_hi:>6.3f}]  "
                  f"{r.sst_g_fid:>8.3f}[{r.sst_g_fid_lo:>6.3f},{r.sst_g_fid_hi:>6.3f}]")


if __name__ == "__main__":
    raise SystemExit(main())
