#!/usr/bin/env python
"""Do the systems' Sahel footprints look like the observed mode of EARLIER decades?

Backs Section 4.4 and Figs. S18-S19. The systems stay exactly as the rest of the pipeline
computed them (footprint and homogeneous SST map regressed on each system's own mode-1 U,
1993-2016 reforecasts, read from `data/interim/mca/`); only the OBSERVED reference changes.
The observed mode is recomputed with the manuscript's own decomposition
(`analysis.obs_windows.observed_mode`) over sliding 24-year windows from 1921 on, using
HadISST1 for SST and the full GPCC Full Data Monthly v2022 record for rainfall.

Stages:
  control  -- observed 1993-2016 mode with HadISST vs the manuscript's OISST one (sanity).
  sliding  -- 24-year windows 1921..1993 x basin; similarity of every system x lead cell
              and of the multi-model composite -> footprint_similarity_windows.csv
  fixed    -- 1942-1964, 1965-1987 and 1993-2016 with a year bootstrap of the OBSERVED
              maps -> footprint_similarity_fixed.csv
  diagnostics -- sign of the observed footprint over Guinea/Sahel and shape of the observed
              ATL SST mode -> obs_window_mode_diagnostics.csv
  figures  -- figS18_footprint_similarity_sliding.png and figS19_atl_mode_windows_maps.png

Usage:
    python scripts/obs_window_similarity.py --stage control
    python scripts/obs_window_similarity.py --stage all
"""
from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import xarray as xr

from sahelsst import config as C
from sahelsst.plotting import maps as MP
from sahelsst.plotting import style as STY
from sahelsst.analysis import metrics as M
from sahelsst.analysis import obs_windows as OW

BASINS = ("PAC", "ATL", "MED")
FIXED_WINDOWS = ((1942, 1964), (1965, 1987), (1993, 2016))
MAP_WINDOWS = ((1942, 1987), (1993, 2016))     # for the ATL map figure
SLIDING_FIRST, SLIDING_LAST = 1921, 1993
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}


# --------------------------------------------------------------------------- #
# The manuscript's system maps (unchanged) and the domains we score them over
# --------------------------------------------------------------------------- #
def load_system_maps(cfg: dict, suffix: str = "") -> dict:
    """Mode-1 footprints and homogeneous SST maps of every cell, as the manuscript wrote them."""
    mdir = C.data_dir("interim", cfg) / "mca"
    foot = xr.open_dataset(mdir / f"mca_footprints{suffix}.nc").sel(mode=1)["precip_het"]
    sst = {b: xr.open_dataset(mdir / f"mca_sst_homog_{b}{suffix}.nc").sel(mode=1)["sst_homog"]
           for b in BASINS}
    return {"rain": foot, "sst": sst}


def figure_systems(cfg: dict) -> set[str]:
    """The systems Fig. 6 / Fig. 10 are built on, read from Fig. 6's own point dump.

    That is 15 of the 16 systems: `ncep_s2` has no q850, so it carries no mechanism and
    drops out of those figures. Reading the dump keeps this experiment on the same cells as
    the figures instead of re-deriving the exclusion here.
    """
    path = C.data_dir("interim", cfg) / "metrics" / "fig5_points.csv"
    return {r["system"] for r in csv.DictReader(open(path))}


def system_cells(foot: xr.DataArray, basin: str,
                 keep: set[str] | None = None) -> list[tuple[str, int, str]]:
    """(system, lead, cell label) for every system x lead cell of `basin` -- Fig. 6 / Fig. 10."""
    tag = f"_{basin}_lead"
    out = []
    for cell in (str(c) for c in foot["cell"].values):
        if cell.startswith("obs_") or tag not in cell:
            continue
        system, _, lead = cell.partition(tag)
        if keep is not None and system not in keep:
            continue
        out.append((system, int(lead), cell))
    return sorted(out)


def gate_cells(cfg: dict, basin: str, lead: int, suffix: str = "",
               keep: set[str] | None = None) -> list[str]:
    """Cells entering the Fig. 5 multi-model composite: those passing the SST skill test at
    that lead."""
    path = C.data_dir("interim", cfg) / "metrics" / f"metrics{suffix}.csv"
    return [f"{r['system']}_{basin}_lead{lead}"
            for r in csv.DictReader(open(path))
            if r["basin"] == basin and int(r["lead"]) == lead
            and r["mode"] == "1" and r["acc_passes"] == "True"
            and (keep is None or r["system"] in keep)]


def domains(cfg: dict, basin: str) -> list[tuple[str, str, list]]:
    """(field, domain name, box) scored for a basin.

    Rainfall over the Sahel box and over West Africa (the manuscript's two footprint
    domains); the SST map over the basin MCA box, plus the tropical Atlantic for ATL so the
    predictor pattern and the rainfall response can be separated.
    """
    out = [("rain", "sahel", cfg["regions"]["SAHEL"]["box"]),
           ("rain", "west_africa", cfg["regression_domains"]["precip"]["box"]),
           ("sst", "mca_box", cfg["regions"][basin]["box"])]
    if basin == "ATL":
        out.append(("sst", "trop_atlantic", [-70, 20, -30, 30]))
    return out


def similarity(obs_map: xr.DataArray, sys_map: xr.DataArray, box) -> dict:
    """Weighted congruence and centred pattern correlation, with the manuscript's weights.

    `metrics.footprint_fidelity` with ``weighting='obs_magnitude'``: w = cos(lat)*|Rg_obs|,
    so the observed pattern OF THAT WINDOW is what says where the comparison counts.
    """
    return M.footprint_fidelity(obs_map, sys_map, domain_box=box, weighting="obs_magnitude")


# --------------------------------------------------------------------------- #
# Vectorised twin of the two metrics, for the bootstrap (checked against `metrics.py`)
# --------------------------------------------------------------------------- #
def _flatten(da: xr.DataArray, box) -> tuple[np.ndarray, np.ndarray]:
    """Map restricted to `box`, flattened, with its cos(lat) weights."""
    lon0, lon1, lat0, lat1 = box
    sub = da.transpose("lat", "lon").sel(lat=slice(lat0, lat1), lon=slice(lon0, lon1))
    cos = np.cos(np.deg2rad(sub["lat"])).broadcast_like(sub)
    return sub.values.ravel(), cos.values.ravel()


def metrics_rows(obs: np.ndarray, sysm: np.ndarray, cos: np.ndarray):
    """Congruence and pattern-corr of every row of `sysm` (n_cells, n_pts) against `obs`.

    Same definitions as `metrics.weighted_congruence` / `weighted_pattern_corr` with
    w = cos(lat)*|obs|, vectorised over cells; points missing in `obs` or in a given cell
    get zero weight, which is what `footprint_fidelity` does cell by cell.
    """
    w0 = cos * np.abs(obs)
    keep = np.isfinite(obs) & np.isfinite(w0) & (w0 > 0)
    o, w0 = obs[keep], w0[keep]
    s = sysm[:, keep]
    good = np.isfinite(s)
    s = np.where(good, s, 0.0)
    w = good * w0

    num = (w * o * s).sum(1)
    den = np.sqrt((w * o * o).sum(1) * (w * s * s).sum(1))
    congr = np.where(den > 0, num / den, np.nan)

    sw = w.sum(1)[:, None]
    om = o - (w * o).sum(1, keepdims=True) / sw
    sm = s - (w * s).sum(1, keepdims=True) / sw
    num = (w * om * sm).sum(1)
    den = np.sqrt((w * om * om).sum(1) * (w * sm * sm).sum(1))
    pcorr = np.where(den > 0, num / den, np.nan)
    return congr, pcorr


# --------------------------------------------------------------------------- #
# Stage: control
# --------------------------------------------------------------------------- #
def stage_control(cfg, fields, sysmaps, args) -> None:
    """Observed 1993-2016 mode from HadISST/GPCC vs the manuscript's OISST/GPCC one."""
    scal = {r["cell"]: r for r in csv.DictReader(
        open(C.data_dir("interim", cfg) / "mca" / f"mca_scalars{args.suffix}.csv"))
        if r["mode"] == "1"}
    rows = []
    print("\nControl: HadISST 1993-2016 observed mode vs the manuscript's OISST mode")
    print(f"{'basin':5} {'field':5} {'domain':14} {'congr':>7} {'pcorr':>7}  "
          f"{'SCFhad':>7} {'SCFois':>7} {'rUZhad':>7} {'rUZois':>7}")
    for basin in BASINS:
        cell = OW.observed_mode(basin, 1993, 2016, cfg=cfg,
                                sst_jas=fields["sst"], precip_jas=fields["tp"],
                                n_permutations=args.n_permutations, seed=args.seed)
        ref = scal[f"obs_{basin}"]
        obs_ref = {"rain": sysmaps["rain"].sel(cell=f"obs_{basin}"),
                   "sst": sysmaps["sst"][basin].sel(cell=f"obs_{basin}")}
        new = {"rain": cell.precip_het.sel(mode=1), "sst": cell.sst_homog.sel(mode=1)}
        for field, dname, box in domains(cfg, basin):
            fid = similarity(obs_ref[field], new[field], box)
            rows.append(dict(basin=basin, field=field, domain=dname,
                             congruence=fid["congruence"], pattern_corr=fid["pattern_corr"],
                             n_points=fid["n_points"],
                             scf_hadisst=float(cell.scf[0]), scf_oisst=float(ref["scf"]),
                             ruz_hadisst=float(cell.r_uv[0]), ruz_oisst=float(ref["r_uv"])))
            print(f"{basin:5} {field:5} {dname:14} {fid['congruence']:+7.3f} "
                  f"{fid['pattern_corr']:+7.3f}  {cell.scf[0]:7.3f} {float(ref['scf']):7.3f} "
                  f"{cell.r_uv[0]:+7.3f} {float(ref['r_uv']):+7.3f}")
    out = C.data_dir("interim", cfg) / "obs_window_control.csv"
    _write_csv(out, rows)
    print(f"OK -> {out}")


# --------------------------------------------------------------------------- #
# Stage: sliding windows
# --------------------------------------------------------------------------- #
def _composites(cfg, sysmaps, basin, leads, suffix, keep):
    """Fig. 5 multi-model composite per lead (one model one vote over the cells passing the
    SST skill test)."""
    have = set(str(c) for c in sysmaps["rain"]["cell"].values)
    comp = {}
    for lead in leads:
        cells = [c for c in gate_cells(cfg, basin, lead, suffix, keep) if c in have]
        if not cells:
            continue
        comp[lead] = {"rain": sysmaps["rain"].sel(cell=cells).mean("cell"),
                      "sst": sysmaps["sst"][basin].sel(cell=cells).mean("cell"),
                      "n": len(cells)}
    return comp


def stage_sliding(cfg, fields, sysmaps, args) -> None:
    rows = []
    t0 = time.time()
    starts = OW.window_starts(SLIDING_FIRST, SLIDING_LAST)
    print(f"\nSliding: {len(starts)} windows x {len(BASINS)} basins "
          f"({OW.WINDOW_LENGTH}-year windows, starting {starts[0]}..{starts[-1]})")
    for basin in BASINS:
        cells = system_cells(sysmaps["rain"], basin, args.keep)
        leads = sorted({ld for _, ld, _ in cells})
        comp = _composites(cfg, sysmaps, basin, leads, args.suffix, args.keep)
        for start in starts:
            end = start + OW.WINDOW_LENGTH - 1
            cell = OW.observed_mode(basin, start, end, cfg=cfg,
                                    sst_jas=fields["sst"], precip_jas=fields["tp"],
                                    n_permutations=args.n_permutations, seed=args.seed)
            gauges = OW.gauge_density(fields["numgauge"], fields["tp"], start, end, cfg)
            obs = {"rain": cell.precip_het.sel(mode=1), "sst": cell.sst_homog.sel(mode=1)}
            base = dict(basin=basin, window_start=start, window_end=end,
                        obs_scf=float(cell.scf[0]), obs_ruz=float(cell.r_uv[0]), **gauges)
            for field, dname, box in domains(cfg, basin):
                smaps = sysmaps["rain"] if field == "rain" else sysmaps["sst"][basin]
                for system, lead, label in cells:
                    fid = similarity(obs[field], smaps.sel(cell=label), box)
                    rows.append(dict(base, system=system, lead=lead, field=field,
                                     domain=dname, congruence=fid["congruence"],
                                     pattern_corr=fid["pattern_corr"]))
                for lead, c in comp.items():
                    fid = similarity(obs[field], c[field], box)
                    rows.append(dict(base, system="composite", lead=lead, field=field,
                                     domain=dname, congruence=fid["congruence"],
                                     pattern_corr=fid["pattern_corr"]))
        print(f"  {basin}: {len(starts)} windows done ({time.time() - t0:.0f}s)")
    out = C.data_dir("interim", cfg) / "footprint_similarity_windows.csv"
    _write_csv(out, rows, order=["basin", "window_start", "window_end", "obs_scf", "obs_ruz",
                                 "gauges_sahel", "gauges_waf", "system", "lead", "field",
                                 "domain", "congruence", "pattern_corr"])
    print(f"OK -> {out}  ({len(rows)} rows)")


# --------------------------------------------------------------------------- #
# Stage: fixed windows with a year bootstrap of the OBSERVED maps
# --------------------------------------------------------------------------- #
def stage_fixed(cfg, fields, sysmaps, args) -> None:
    rows = []
    reps: dict[tuple, tuple] = {}          # per-replicate medians, for the window comparison
    print(f"\nFixed windows, year bootstrap of the OBSERVED maps "
          f"({args.n_boot} replicates, seed {args.seed}); systems held fixed")
    for basin in BASINS:
        cells = system_cells(sysmaps["rain"], basin, args.keep)
        labels = [c for _, _, c in cells]
        for start, end in FIXED_WINDOWS:
            cell = OW.observed_mode(basin, start, end, cfg=cfg,
                                    sst_jas=fields["sst"], precip_jas=fields["tp"],
                                    n_permutations=args.n_permutations, seed=args.seed)
            gauges = OW.gauge_density(fields["numgauge"], fields["tp"], start, end, cfg)
            prep = OW.observed_prepped(basin, start, end, cfg=cfg,
                                       sst_jas=fields["sst"], precip_jas=fields["tp"])
            nyr = len(prep["years"])
            draws = np.random.default_rng(args.seed).integers(0, nyr, size=(args.n_boot, nyr))
            # Each replicate's observed maps, kept flat over the valid columns; the gather
            # index below turns them into a domain's point vector without touching xarray.
            boot = {"sst": np.empty((args.n_boot, prep["y_reg"].shape[1])),
                    "rain": np.empty((args.n_boot, prep["z_reg"].shape[1]))}
            for b in range(args.n_boot):
                boot["sst"][b], boot["rain"][b] = OW.observed_maps_from_years(prep, draws[b])

            obs = {"rain": cell.precip_het.sel(mode=1), "sst": cell.sst_homog.sel(mode=1)}
            for field, dname, box in domains(cfg, basin):
                smaps = sysmaps["rain"] if field == "rain" else sysmaps["sst"][basin]
                point = [similarity(obs[field], smaps.sel(cell=c), box) for c in labels]
                sys_flat = np.vstack([_flatten(smaps.sel(cell=c), box)[0] for c in labels])
                idx, cos = OW.domain_gather(prep, "y" if field == "sst" else "z", box)
                bc = np.empty(args.n_boot)
                bp = np.empty(args.n_boot)
                for b in range(args.n_boot):
                    cg, pc = metrics_rows(OW.gather(boot[field][b], idx), sys_flat, cos)
                    bc[b] = np.nanmedian(cg)
                    bp[b] = np.nanmedian(pc)
                reps[(basin, start, end, field, dname)] = (bc, bp)
                rows.append(dict(
                    basin=basin, window_start=start, window_end=end,
                    n_years=end - start + 1, obs_scf=float(cell.scf[0]),
                    obs_ruz=float(cell.r_uv[0]), **gauges,
                    field=field, domain=dname, n_cells=len(labels),
                    median_congruence=float(np.nanmedian([p["congruence"] for p in point])),
                    congruence_lo=float(np.percentile(bc, 2.5)),
                    congruence_hi=float(np.percentile(bc, 97.5)),
                    median_pattern_corr=float(np.nanmedian([p["pattern_corr"] for p in point])),
                    pattern_corr_lo=float(np.percentile(bp, 2.5)),
                    pattern_corr_hi=float(np.percentile(bp, 97.5)),
                ))
            print(f"  {basin} {start}-{end}: SCF={cell.scf[0]:.3f} rUZ={cell.r_uv[0]:+.3f} "
                  f"gauges/cell(Sahel)={gauges['gauges_sahel']:.2f}")
    out = C.data_dir("interim", cfg) / "footprint_similarity_fixed.csv"
    _write_csv(out, rows)
    print(f"OK -> {out}  ({len(rows)} rows)")

    # Marginal 95% intervals overlap heavily, so also answer the question that was actually
    # asked -- is the earlier window a better match than 1993-2016? -- as P(similarity of
    # window A > similarity of 1993-2016) over the replicates.
    cmp_rows = []
    for (basin, start, end, field, dname), (bc, bp) in reps.items():
        if (start, end) == (1993, 2016):
            continue
        ref_c, ref_p = reps[(basin, 1993, 2016, field, dname)]
        cmp_rows.append(dict(
            basin=basin, window_start=start, window_end=end, field=field, domain=dname,
            delta_congruence=float(np.median(bc - ref_c)),
            p_congruence_gt_1993=float(np.mean(bc > ref_c)),
            delta_pattern_corr=float(np.median(bp - ref_p)),
            p_pattern_corr_gt_1993=float(np.mean(bp > ref_p)),
        ))
    out2 = C.data_dir("interim", cfg) / "footprint_similarity_window_contrast.csv"
    _write_csv(out2, cmp_rows)
    print(f"OK -> {out2}  ({len(cmp_rows)} rows)")
    for r in cmp_rows:
        print(f"  {r['basin']:4} {r['window_start']}-{r['window_end']} {r['field']:4} "
              f"{r['domain']:14} vs 1993-2016: dcongr={r['delta_congruence']:+.3f} "
              f"P={r['p_congruence_gt_1993']:.2f} | dpcorr={r['delta_pattern_corr']:+.3f} "
              f"P={r['p_pattern_corr_gt_1993']:.2f}")


# --------------------------------------------------------------------------- #
# Stage: sign / pattern diagnostics of the observed mode of each fixed window
# --------------------------------------------------------------------------- #
# Diagnostic sub-boxes. They are NOT manuscript domains; they only turn the maps into
# numbers so the sign of the footprint and the shape of the SST mode can be quoted from a
# CSV instead of read off a figure. The Guinea box shares the Sahel box longitudes and sits
# just south of it; the two Atlantic SST boxes separate the equatorial tongue from the
# northern tropical Atlantic inside the ATL regression domain.
DIAG_BOXES = {
    "guinea_coast": [-15, 15, 4, 10],
    "sahel": None,                                  # filled from config
    "equatorial_atlantic": [-30, 10, -5, 5],
    "north_tropical_atlantic": [-60, -15, 5, 25],
}


def _diag_row(cfg, basin, rain, sst, boxes, **extra) -> dict:
    """Guinea/Sahel footprint means and (for ATL) the equatorial vs northern Atlantic means."""
    from sahelsst.preprocess import pipeline as P
    row = dict(basin=basin, **extra,
               rain_guinea=float(P.region_mean(rain, boxes["guinea_coast"])),
               rain_sahel=float(P.region_mean(rain, boxes["sahel"])))
    if basin == "ATL":
        row["sst_equatorial"] = float(P.region_mean(sst, boxes["equatorial_atlantic"]))
        row["sst_north_tropical"] = float(P.region_mean(sst,
                                                        boxes["north_tropical_atlantic"]))
        row["sst_nta_over_eq"] = (row["sst_north_tropical"] / row["sst_equatorial"]
                                  if row["sst_equatorial"] else float("nan"))
    else:
        row["sst_equatorial"] = row["sst_north_tropical"] = row["sst_nta_over_eq"] = float("nan")
    return row


def stage_diagnostics(cfg, fields, sysmaps, args) -> None:
    """Footprint sign and SST-pattern shape, for the observed windows AND for the systems."""
    boxes = dict(DIAG_BOXES)
    boxes["sahel"] = cfg["regions"]["SAHEL"]["box"]
    windows = list(dict.fromkeys(list(FIXED_WINDOWS) + list(MAP_WINDOWS)))
    rows = []
    print("\nDiagnostics: footprint sign over Guinea/Sahel, and shape of the ATL SST mode")
    for basin in BASINS:
        for start, end in windows:
            cell = OW.observed_mode(basin, start, end, cfg=cfg,
                                    sst_jas=fields["sst"], precip_jas=fields["tp"],
                                    n_permutations=args.n_permutations, seed=args.seed)
            row = _diag_row(cfg, basin, cell.precip_het.sel(mode=1),
                            cell.sst_homog.sel(mode=1), boxes,
                            source="observed", label=f"{start}-{end}",
                            window_start=start, window_end=end,
                            scf=float(cell.scf[0]), ruz=float(cell.r_uv[0]))
            rows.append(row)
            print(f"  obs {basin} {start}-{end}: rain Guinea={row['rain_guinea']:+.3f} "
                  f"Sahel={row['rain_sahel']:+.3f}"
                  + (f" | SST eq={row['sst_equatorial']:+.3f} "
                     f"NTA={row['sst_north_tropical']:+.3f} "
                     f"NTA/eq={row['sst_nta_over_eq']:+.2f}" if basin == "ATL" else ""))

    # The systems, scored the same way, so their pattern can be placed against the windows.
    for basin in BASINS:
        cells = system_cells(sysmaps["rain"], basin, args.keep)
        for lead, c in _composites(cfg, sysmaps, basin, sorted({ld for _, ld, _ in cells}),
                                   args.suffix, args.keep).items():
            rows.append(_diag_row(cfg, basin, c["rain"], c["sst"], boxes,
                                  source="composite", label=f"composite_lead{lead}",
                                  window_start=1993, window_end=2016,
                                  scf=float("nan"), ruz=float("nan")))
        for _, _, label in cells:
            rows.append(_diag_row(cfg, basin, sysmaps["rain"].sel(cell=label),
                                  sysmaps["sst"][basin].sel(cell=label), boxes,
                                  source="system", label=label,
                                  window_start=1993, window_end=2016,
                                  scf=float("nan"), ruz=float("nan")))
    for basin in BASINS:
        sub = [r for r in rows if r["basin"] == basin and r["source"] == "system"]
        med = {k: float(np.nanmedian([r[k] for r in sub]))
               for k in ("rain_guinea", "rain_sahel", "sst_equatorial",
                         "sst_north_tropical", "sst_nta_over_eq")}
        extra = (f" | SST eq={med['sst_equatorial']:+.3f} "
                 f"NTA={med['sst_north_tropical']:+.3f} "
                 f"NTA/eq={med['sst_nta_over_eq']:+.2f}") if basin == "ATL" else ""
        print(f"  systems {basin} (median of {len(sub)} cells): "
              f"rain Guinea={med['rain_guinea']:+.3f} "
              f"Sahel={med['rain_sahel']:+.3f}{extra}")
    out = C.data_dir("interim", cfg) / "obs_window_mode_diagnostics.csv"
    _write_csv(out, rows, order=["basin", "source", "label", "window_start", "window_end",
                                 "scf", "ruz", "rain_guinea", "rain_sahel", "sst_equatorial",
                                 "sst_north_tropical", "sst_nta_over_eq"])
    print(f"OK -> {out}")


# --------------------------------------------------------------------------- #
def _write_csv(path: Path, rows: list[dict], order: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=order or list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", default="all",
                    choices=["control", "sliding", "fixed", "diagnostics", "figures", "all"])
    ap.add_argument("--n-permutations", type=int, default=1000,
                    help="permutations for the observed regression significance")
    ap.add_argument("--n-boot", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--detrend", action="store_true",
                    help="use the manuscript's detrended supplement instead of the primary")
    ap.add_argument("--all-systems", action="store_true",
                    help="score the 16 systems instead of the 15 behind Fig. 6 / Fig. 10")
    MP.add_output_args(ap, STY.DPI)
    args = ap.parse_args()
    args.suffix = "_detrend" if args.detrend else ""

    cfg = C.load_config()
    t0 = time.time()
    sst = OW.load_long_sst(cfg)
    tp, numgauge = OW.load_long_precip(cfg)
    fields = {"sst": OW.jas_annual(sst), "tp": OW.jas_annual(tp),
              "numgauge": OW.jas_annual(numgauge)}
    print(f"long obs loaded ({time.time() - t0:.0f}s): "
          f"HadISST {fields['sst'].year.values[0]}-{fields['sst'].year.values[-1]}, "
          f"GPCC v2022 {fields['tp'].year.values[0]}-{fields['tp'].year.values[-1]}")
    sysmaps = load_system_maps(cfg, args.suffix)
    args.keep = None if args.all_systems else figure_systems(cfg)
    print(f"systems scored: {'all 16' if args.keep is None else f'{len(args.keep)} (Fig. 6 set)'}"
          f"; composite = Fig. 5 (cells passing the SST skill test, one model one vote)")

    if args.stage in ("control", "all"):
        stage_control(cfg, fields, sysmaps, args)
    if args.stage in ("sliding", "all"):
        stage_sliding(cfg, fields, sysmaps, args)
    if args.stage in ("fixed", "all"):
        stage_fixed(cfg, fields, sysmaps, args)
    if args.stage in ("diagnostics", "all"):
        stage_diagnostics(cfg, fields, sysmaps, args)
    if args.stage in ("figures", "all"):
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        from obs_window_figures import make_figures
        make_figures(cfg, fields, sysmaps, args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
