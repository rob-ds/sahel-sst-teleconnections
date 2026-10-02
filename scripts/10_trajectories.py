#!/usr/bin/env python
"""F5 (manuscrito) — trayectorias faro: deriva de cada sistema con el lead en el plano skill×footprint.

Por cuenca (panel), cada sistema es una trayectoria que une sus leads 1→2→3 (flecha hacia el lead 3)
en (X=skill ACC de SST, Y=fidelidad de ESTRUCTURA del footprint). La línea se colorea por la
fidelidad de MECANISMO media del sistema → muestra a la vez: cómo se degrada con el lead (deriva),
qué cuenca, y si el mecanismo acompaña.

PRIMARIO = señal completa; `--detrend` = suplemento.

Uso:
    python scripts/10_trajectories.py
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams["hatch.linewidth"] = 0.35      # diagonales finas (gate ACC)
plt.rcParams["axes.linewidth"] = 0.6        # recuadros de panel finos

from sahelsst import config as C
from sahelsst.plotting import maps as MP
from sahelsst import systems as SY
from sahelsst.analysis import mechanism as ME

BASINS = ("PAC", "ATL", "MED")
COL = {"PAC": "#d1495b", "ATL": "#3a7ca5", "MED": "#e3a008"}
BMK = {"PAC": "o", "ATL": "s", "MED": "^"}        # marcador = cuenca (concordancia con F7)
# Spectral_r: divergente SIN blanco (azul=−, verde-amarillo≈0, rojo=+) → todo coloreado
MECH_CMAP = "Spectral_r"; MECH_VMIN, MECH_VMAX = -1.0, 1.0
# métrica de mecanismo a mostrar: combinada (titular) o cada firma por separado (suplementario)
MKEY = {"combined": "mean", "min": "min", "large": "large", "local": "local"}
MLABEL = {"combined": "MECHANISM fidelity (mean large-scale + local)",
          "min": "MECHANISM fidelity (min large-scale/local)",
          "large": "large-scale mechanism fidelity (congruence)",
          "local": "local mechanism fidelity (congruence)"}
# convención GLOBAL de tamaño: más grande = menos lag (lead 1 mayor, encoge con el lag)
SZ = {1: 130, 2: 80, 3: 40}          # nube (puntos individuales, opacos)
MSZ = {1: 340, 2: 240, 3: 150}       # rombo del multi-modelo medio (con transparencia)


def _read(path):
    return list(csv.DictReader(open(path)))


def _plet(ax, letter, *, inside=True):
    """Letra de panel (a)-(f). inside=True → recuadro blanco dentro (scatter); False → encima (matriz)."""
    if inside:
        ax.text(0.025, 0.975, f"({letter})", transform=ax.transAxes, va="top", ha="left",
                fontsize=13, fontweight="bold", zorder=10,
                bbox=dict(boxstyle="square,pad=0.25", fc="white", ec="0.4", lw=0.6))
    else:
        ax.text(0.0, 1.012, f"({letter})", transform=ax.transAxes, va="bottom", ha="left",
                fontsize=13, fontweight="bold")


def _robust_set(mdir, suffix, metric):
    """Robust cells for the displayed metric, by the single rule `ME.is_robust` (CI lo > 0).

    combined(mean)/min -> COMBINED bootstrap (shared resampling, the metric's own CI);
    large/local -> per-signature bootstrap. Returns None (no marking) if the CSV is missing.
    """
    if metric in ("combined", "min"):
        p = mdir / f"mechanism_boot_combined{suffix}.csv"
        if not p.exists():
            print("  [aviso] falta mechanism_boot_combined → sin marca de robustez")
            return None
        lo = "mean_lo" if metric == "combined" else "min_lo"
        return {(r["system"], r["basin"], int(r["lead"])) for r in _read(p) if ME.is_robust(r[lo])}
    p = mdir / f"mechanism_boot{'' if metric == 'large' else '_local'}{suffix}.csv"
    if not p.exists():
        print("  [aviso] falta el bootstrap por firma → sin marca de robustez")
        return None
    return {(r["system"], r["basin"], int(r["lead"]))
            for r in _read(p) if ME.is_robust(r["mech_congruence_lo"])}


def _robust_source(mdir, suffix, metric):
    """(file name, all cells) of the bootstrap table `_robust_set` reads, or None if absent."""
    name = (f"mechanism_boot_combined{suffix}.csv" if metric in ("combined", "min") else
            f"mechanism_boot{'' if metric == 'large' else '_local'}{suffix}.csv")
    p = mdir / name
    return (name, [(r["system"], r["basin"], r["lead"]) for r in _read(p)]) if p.exists() else None


def _scatter(ax, basin, traj, cmap, norm, *, ylabel=False, legend=False,
             robust=None, mark="desat", mmic=None):
    """Nube (todos los modelos×leads, tamaño=lead) + flecha del multi-modelo medio L1→L3.

    Con mark='desat' las celdas NO robustas (IC del mecanismo cruza 0) se agrisan; solo las
    robustas conservan el color del mecanismo → la robustez domina visualmente."""
    from matplotlib.lines import Line2D
    desat = (robust is not None and mark == "desat")
    for (b, sys_), pts in traj.items():
        if b != basin:
            continue
        for (ld, x, y, mc, _s) in pts:
            is_rob = (not desat) or ((sys_, basin, ld) in robust)
            if is_rob:
                ax.scatter(x, y, s=SZ[ld], c=[mc], cmap=cmap, norm=norm, marker=BMK[basin],
                           alpha=0.95, edgecolors="0.2", linewidths=0.7, zorder=3)
            else:                                # no robusta → hueco, circunferencia coloreada
                ax.scatter(x, y, s=SZ[ld], marker=BMK[basin], facecolors="none",
                           edgecolors=[cmap(norm(mc))], linewidths=2.2, alpha=0.95, zorder=2)
    mean = []
    for ld in (1, 2, 3):
        cs = [p for (b, _), v in traj.items() if b == basin for p in v if p[0] == ld]
        if not cs:
            continue
        ic = mmic.get((basin, ld)) if mmic else None     # IC95 de la MEDIA multi-modelo
        mean.append((ld, np.mean([c[1] for c in cs]), np.mean([c[2] for c in cs]),
                     np.mean([c[3] for c in cs]), ic))
    mx = [m[1] for m in mean]; my = [m[2] for m in mean]
    ax.plot(mx, my, "-", color="0.2", lw=2.4, alpha=0.6, zorder=4, solid_capstyle="round")
    if len(mean) >= 2:
        ax.annotate("", xy=(mx[-1], my[-1]), xytext=(mx[-2], my[-2]),
                    arrowprops=dict(arrowstyle="-|>", color="0.2", lw=2.4, alpha=0.6,
                                    mutation_scale=20), zorder=4)
    for (ld, x, y, mc, ic) in mean:
        if ic is not None:        # IC95 de la MEDIA multi-modelo (bootstrap de años emparejado)
            ax.errorbar(x, y, xerr=[[max(0, x - ic[0])], [max(0, ic[1] - x)]],
                        yerr=[[max(0, y - ic[2])], [max(0, ic[3] - y)]], fmt="none",
                        ecolor="0.25", elinewidth=1.0, capsize=2.5, alpha=0.75, zorder=6)
        ax.scatter(x, y, s=MSZ[ld], c=[mc], cmap=cmap, norm=norm, marker=BMK[basin], alpha=0.5,
                   edgecolors="k", linewidths=1.6, zorder=7)
        ax.annotate(f"L{ld}", (x, y), fontsize=11.5, fontweight="bold",
                    xytext=(7, 7), textcoords="offset points", zorder=8)
    ax.set_axisbelow(True)
    ax.grid(True, color="0.85", lw=0.6, zorder=0)         # rejilla gris H+V
    ax.axhline(0, color="0.55", lw=0.8, zorder=0.5)       # referencia de estructura nula
    ax.set_xlim(0, 1); ax.set_ylim(-1, 1)
    ax.set_xlabel("SST skill (ACC of the basin SST index)", fontsize=13)
    if ylabel:
        ax.set_ylabel("footprint STRUCTURE fidelity", fontsize=14)
    ax.tick_params(labelsize=12, labelleft=ylabel)        # números de ejes mayores; Y solo en panel izq.
    if legend:
        mk = BMK[basin]                                   # leyenda propia; marcador = cuenca
        leg = ([Line2D([], [], marker=mk, color="0.5", ls="", ms=np.sqrt(SZ[l]),
                       label=f"lead {l}") for l in (1, 2, 3)] +
               [Line2D([], [], marker=mk, mfc="0.6", mec="k", ls="", ms=11, alpha=0.6,
                       label="multi-model mean")])
        if desat:
            leg.append(Line2D([], [], marker=mk, mfc="none", mec="0.3", mew=2.0, ls="", ms=9,
                              label="not robust (hollow)"))
        ax.legend(handles=leg, fontsize=8, loc="lower right", framealpha=0.45,
                  borderpad=0.6, labelspacing=0.5, handletextpad=0.5)


def _mark_cell(ax, j, i, style):
    """Resalta una celda ROBUSTA (IC del mecanismo NO cruza 0) con el estilo elegido."""
    if style == "border":
        ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, fill=False, edgecolor="k",
                                   linewidth=2.0, zorder=4))
    elif style == "hatch":
        ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, fill=False, hatch="////",
                                   edgecolor="k", linewidth=0, zorder=2.5))
    elif style == "asterisk":
        ax.text(j + 0.34, i - 0.30, "*", ha="center", va="center", fontsize=10,
                color="k", zorder=4)


def _fingerprint(ax, basin, cell, systems, cmap, norm, *, ylabels=False,
                 robust=None, mark="border"):
    """Matriz sistemas×lead: color=mecanismo, nº=valor; gris = no pasa gate ACC; borde = ROBUSTA."""
    Z = np.full((len(systems), 3), np.nan)
    for i, s in enumerate(systems):
        for j, ld in enumerate((1, 2, 3)):
            if (s, basin, ld) in cell:
                Z[i, j] = cell[(s, basin, ld)][0]
    cmap = cmap.copy(); cmap.set_bad("0.9")     # gris claro = celda ausente (≠ blanco de valor 0)
    ax.imshow(Z, cmap=cmap, norm=norm, aspect="auto")
    desat = (robust is not None and mark == "desat")
    for i, s in enumerate(systems):
        for j, ld in enumerate((1, 2, 3)):
            if (s, basin, ld) not in cell:
                continue
            val, passes = cell[(s, basin, ld)]
            is_rob = robust is not None and (s, basin, ld) in robust
            if desat:
                # color pleno SIEMPRE (barra con sentido) + borde negro uniforme. ROBUSTA → sello
                # triangular en la esquina superior derecha. Hatch diagonal = NO pasa gate ACC.
                ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, fill=False,
                                           edgecolor="k", linewidth=0.6, zorder=4))
                if not passes:
                    ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, fill=False, hatch="/////",
                                               edgecolor="k", linewidth=0, zorder=3.5))
                if is_rob:
                    t = 0.34                      # sello = triángulo de la esquina sup. derecha
                    ax.add_patch(plt.Polygon([(j + .5 - t, i - .5), (j + .5, i - .5),
                                              (j + .5, i - .5 + t)], closed=True,
                                             facecolor="k", edgecolor="none", zorder=5))
                txtcol = "k"
            else:
                if not passes:                   # no pasa gate ACC → tapa gris (conserva nº)
                    ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, facecolor="0.65",
                                               alpha=0.75, ec="none", zorder=2))
                if robust is not None and mark == "greynum":
                    txtcol = "k" if is_rob else "0.5"    # robustas en negro, resto gris
                else:
                    txtcol = "k"
                    if is_rob:                            # robusta → resaltar (borde)
                        _mark_cell(ax, j, i, mark)
            ax.text(j, i, f"{val:+.2f}", ha="center", va="center", fontsize=10.5,
                    color=txtcol, zorder=5)
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["L1", "L2", "L3"], fontsize=12)
    ax.set_yticks(range(len(systems)))
    ax.set_yticklabels([SY.display_name(s) if ylabels else "" for s in systems], fontsize=10)
    ax.tick_params(length=0)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--detrend", action="store_true")
    ap.add_argument("--no-fingerprint", action="store_true",
                    help="solo trayectorias (sin la matriz sistemas×lead); por defecto = compuesto")
    ap.add_argument("--cmap", default=MECH_CMAP, help="colormap del mecanismo (prueba de estilo)")
    ap.add_argument("--metric", choices=["combined", "min", "large", "local"], default="combined",
                    help="combined=media; min=mínimo (titular candidato); large/local=cada firma")
    ap.add_argument("--ic-mark", choices=["desat", "border", "hatch", "asterisk", "greynum", "none"],
                    default="desat", help="encoding de ROBUSTEZ (IC del mecanismo no cruza 0); "
                    "desat=agrisa las no robustas (canónico), border=borde en robustas")
    MP.add_output_args(ap, 600)
    args = ap.parse_args()

    cfg = C.load_config()
    suffix = "_detrend" if args.detrend else ""
    mtag = "" if args.metric == "combined" else f"_{args.metric}"
    imtag = "" if args.ic_mark == "desat" else f"_{args.ic_mark}"   # desat = canónico
    mdir = C.data_dir("interim", cfg) / "metrics"
    met = {(r["system"], r["basin"], r["lead"]): r for r in _read(mdir / f"metrics{suffix}.csv")}
    comb = ME.combined_mechanism(cfg, detrend=args.detrend)   # gran escala + local + media
    robust = _robust_set(mdir, suffix, args.metric) if args.ic_mark != "none" else None

    # IC año-bootstrap por sistema (x=acc_index, y=m1_structure) → para el IC de los rombos
    bic = {}
    bpath = mdir / f"bootstrap{suffix}.csv"
    if bpath.exists():
        for r in _read(bpath):
            try:
                bic[(r["system"], r["basin"], int(r["lead"]))] = (
                    float(r["acc_index_lo"]), float(r["acc_index_hi"]),
                    float(r["m1_structure_lo"]), float(r["m1_structure_hi"]))
            except (ValueError, KeyError):
                pass
    else:
        print("  [aviso] falta bootstrap.csv → rombos sin IC")
        bic = None

    # IC95 de la MEDIA multi-modelo: promedio ENTRE SISTEMAS réplica a réplica y percentiles
    # 2.5/97.5 sobre réplicas. Requiere el sorteo de años COMPARTIDO entre sistemas, que es lo
    # que garantiza bootstrap_reps (ver `_cell_reps` en 07_bootstrap.py). NO es la media de los
    # IC individuales (esa se conserva en fig5_multimodel.csv con sufijo _persys).
    reps = None
    rpath = mdir / f"bootstrap_reps{suffix}.npz"
    if rpath.exists():
        reps = np.load(rpath)
    else:
        print("  [aviso] falta bootstrap_reps.npz → rombos sin IC "
              "(genéralo con: python scripts/07_bootstrap.py --jobs 8)")

    def _mean_ci(basin, lead, syss):
        """(xlo, xhi, ylo, yhi) del IC95 de la media multi-modelo, o None."""
        if reps is None:
            return None
        out = []
        for k in ("acc_index", "m1_structure"):
            a = [reps[f"{s}|{basin}|{lead}|{k}"] for s in syss
                 if f"{s}|{basin}|{lead}|{k}" in reps]
            if not a:
                return None
            m = np.nanmean(np.vstack(a), axis=0)          # media entre sistemas, por réplica
            out += [float(np.nanpercentile(m, 2.5)), float(np.nanpercentile(m, 97.5))]
        return tuple(out)

    # agrupar por (cuenca, sistema) → trayectoria; y lookup plano por celda (mech + gate)
    traj = {}
    cell = {}
    for k, m in met.items():
        if k not in comb:
            continue
        sys_, basin, lead = k[0], k[1], int(k[2])
        mc = comb[k][MKEY[args.metric]]
        traj.setdefault((basin, sys_), []).append(
            (lead, float(m["acc_index"]), float(m["m1_structure"]), mc, sys_))
        cell[(sys_, basin, lead)] = (mc, m["acc_passes"] == "True")
    for v in traj.values():
        v.sort()
    systems = SY.order_systems({s for (_, s) in traj})     # orden de Tabla 1 (no alfabético)

    # join guard: name lost cells; stop unless the loss is the known CFSv2 exclusion
    ME.check_join(cell, {f"metrics{suffix}": met, f"mechanism{suffix}": comb},
                  label=f"10 metrics x mechanism{suffix}")
    for metric in {args.metric, "combined"}:           # displayed marks + the combined dump
        src = _robust_source(mdir, suffix, metric)
        if src is not None:
            ME.check_coverage(cell, src[1], label=f"10 robustness lookup{suffix}", name=src[0])
    if bic is not None:
        ME.check_coverage(cell, bic, label=f"10 CI lookup{suffix}", name=f"bootstrap{suffix}.csv")
    if reps is not None:
        ME.check_coverage(cell, [tuple(k.split("|")[:3]) for k in reps.files if "|" in k],
                          label=f"10 CI lookup{suffix}", name=f"bootstrap_reps{suffix}.npz")

    mmic = {}
    for basin in BASINS:
        for ld in (1, 2, 3):
            syss = sorted({s for (b, s), v in traj.items() if b == basin
                           and any(pt[0] == ld for pt in v)})
            ci = _mean_ci(basin, ld, syss)
            if ci is not None:
                mmic[(basin, ld)] = ci

    # volcados (fuente de los números del texto). Independientes de --metric/--ic-mark: siempre
    # mecanismo COMBINADO (media gran escala+local) y robustez = mean_lo > 0 del bootstrap combinado.
    comb_rob = _robust_set(mdir, suffix, "combined") or set()
    with open(mdir / f"fig5_points{suffix}.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["system", "basin", "lead", "acc_index", "m1_structure", "mech_mean",
                    "robust", "acc_passes"])
        for k, m in sorted(met.items()):
            if k not in comb:
                continue
            sys_, basin, lead = k[0], k[1], int(k[2])
            w.writerow([sys_, basin, lead, m["acc_index"], m["m1_structure"],
                        repr(comb[k]["mean"]), (sys_, basin, lead) in comb_rob,
                        m["acc_passes"] == "True"])
    print(f"OK -> {mdir / f'fig5_points{suffix}.csv'}")

    # multi-modelo: medias por (cuenca, lead) + IC95 DE LA MEDIA (barras de error dibujadas) y,
    # para comparación, la media de los IC por sistema que se dibujaba antes (sufijo _persys).
    with open(mdir / f"fig5_multimodel{suffix}.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["basin", "lead", "n", "acc_index", "m1_structure", "mech_mean",
                    "acc_lo", "acc_hi", "struct_lo", "struct_hi",
                    "n_ci_persys", "acc_lo_persys", "acc_hi_persys",
                    "struct_lo_persys", "struct_hi_persys"])
        for basin in BASINS:
            for ld in (1, 2, 3):
                cs = [p for (b, _), v in traj.items() if b == basin for p in v if p[0] == ld]
                if not cs:
                    continue
                rows = [bic[(c[4], basin, ld)] for c in cs
                        if bic is not None and (c[4], basin, ld) in bic]
                ps = ([repr(float(np.mean([r[k] for r in rows]))) for k in range(4)]
                      if rows else ["", "", "", ""])
                ci = mmic.get((basin, ld))
                # mech SIEMPRE combinado (no c[3], que seguiría a --metric y contaminaría el CSV)
                mech = float(np.mean([comb[(c[4], basin, str(ld))]["mean"] for c in cs]))
                w.writerow([basin, ld, len(cs)] +
                           [repr(float(np.mean([c[i] for c in cs]))) for i in (1, 2)] +
                           [repr(mech)] +
                           ([repr(v) for v in ci] if ci else ["", "", "", ""]) +
                           [len(rows)] + ps)
    print(f"OK -> {mdir / f'fig5_multimodel{suffix}.csv'}")

    figd = MP.figure_dir(args)
    filt = "detrended (attribution)" if args.detrend else "full signal (primary)"
    cmap = plt.get_cmap(args.cmap); norm = plt.Normalize(MECH_VMIN, MECH_VMAX)
    ctag = "" if args.cmap == MECH_CMAP else f"_{args.cmap}"   # tag de prueba de estilo

    if not args.no_fingerprint:
        fig = plt.figure(figsize=(16, 11))
        gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.55], hspace=0.16, wspace=0.1,
                              left=0.07, right=0.98, top=0.95, bottom=0.10)
        for j, basin in enumerate(BASINS):
            axs = fig.add_subplot(gs[0, j])
            _scatter(axs, basin, traj, cmap, norm, ylabel=(j == 0), legend=True,
                     robust=robust, mark=args.ic_mark, mmic=mmic)
            axs.set_title(basin, fontsize=16, color=COL[basin], fontweight="bold")
            _plet(axs, "abc"[j])
            axf = fig.add_subplot(gs[1, j])
            _fingerprint(axf, basin, cell, systems, cmap, norm, ylabels=(j == 0),
                         robust=robust, mark=args.ic_mark)
            _plet(axf, "def"[j], inside=False)
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
        cax = fig.add_axes([0.27, 0.036, 0.46, 0.030])     # horizontal, centrada, ~46% del ancho
        cb = fig.colorbar(sm, cax=cax, orientation="horizontal",
                          ticks=[-1, -0.5, 0, 0.5, 1])
        cb.set_label(MLABEL[args.metric], size=14)         # igualado a "footprint STRUCTURE fidelity"
        cb.ax.tick_params(labelsize=13)
        # sin título embebido: el número de figura vive solo en el caption del manuscrito.
        # combined = cuerpo (F5); large/local = suplementarias S12/S13 (réplicas por firma).
        SUP = {"large": "S12", "local": "S13"}
        prefix = f"fig{SUP[args.metric]}" if args.metric in SUP else "fig5"
        out = figd / f"{prefix}_trajectories_fingerprint{mtag}{imtag}{suffix}{ctag}.png"
    else:
        fig, axes = plt.subplots(1, 3, figsize=(16, 5.6), sharex=True, sharey=True)
        for k, (ax, basin) in enumerate(zip(axes, BASINS)):
            _scatter(ax, basin, traj, cmap, norm, ylabel=(basin == BASINS[0]),
                     legend=True, robust=robust, mark=args.ic_mark, mmic=mmic)
            ax.set_title(basin, fontsize=12, color=COL[basin], fontweight="bold")
            _plet(ax, "abc"[k])
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
        cb = fig.colorbar(sm, ax=axes, fraction=0.022, pad=0.015)
        cb.set_label(MLABEL[args.metric], size=9)
        # sin título embebido
        out = figd / f"fig5_trajectories{mtag}{suffix}.png"

    fig.savefig(out, dpi=args.dpi, bbox_inches="tight")
    print(f"OK -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
