"""Helpers de mapas (cartopy) compartidos por figuras diagnósticas y de manuscrito.

Cocina común: ejes con costas/gridlines, campo divergente centrado en cero, stippling de
significación (no se esconde el patrón — D-12: M1 mide la forma), cajas de región y colorbar
compartida. Convenios de estilo (acordados 2026-06-17): precip → BrBG (verde húmedo / marrón
seco), SST → RdBu_r; significación = stippling; proyección PlateCarree (regional; el mecanismo
pan-tropical de PAC usará extent ancho).
"""
from __future__ import annotations

import argparse
from pathlib import Path

import cartopy.crs as ccrs
import cartopy.feature as cfeature
import numpy as np
import xarray as xr

FIGURE_DIR = Path(__file__).resolve().parents[3] / "figures" / "diagnostic"


def add_output_args(ap: argparse.ArgumentParser, dpi: float) -> None:
    """--dpi / --out-dir for a figure script. The defaults reproduce the existing output
    (`dpi` as the script always saved it, into figures/diagnostic/)."""
    ap.add_argument("--dpi", type=float, default=dpi,
                    help=f"savefig resolution of the manuscript figure (default {dpi})")
    ap.add_argument("--out-dir", type=Path, default=None,
                    help="write every figure of this run here instead of figures/diagnostic/")


def figure_dir(args: argparse.Namespace) -> Path:
    """Output directory chosen by add_output_args, created if needed."""
    d = args.out_dir if args.out_dir is not None else FIGURE_DIR
    d.mkdir(parents=True, exist_ok=True)
    return d


# paletas por tipo de campo
CMAP = {"precip": "BrBG", "sst": "RdBu_r", "msl": "RdBu_r", "wind": "RdBu_r"}
PROJ = ccrs.PlateCarree()


def make_map_ax(ax, extent=None, *, coast_lw=0.6, land=False, gridlines=True,
                labels_left=True, labels_bottom=True, label_size=7):
    """Configura un eje cartopy: costas, (tierra), extent y gridlines con etiquetas."""
    ax.add_feature(cfeature.COASTLINE, linewidth=coast_lw)
    if land:
        ax.add_feature(cfeature.LAND, facecolor="0.9", zorder=0)
    if extent is not None:
        ax.set_extent(extent, crs=PROJ)
    if gridlines:
        gl = ax.gridlines(draw_labels=True, linewidth=0.6, color="0.6", alpha=0.5)
        gl.top_labels = False
        gl.right_labels = False
        gl.left_labels = labels_left
        gl.bottom_labels = labels_bottom
        gl.xlabel_style = gl.ylabel_style = {"size": label_size}
    return ax


def pad_aspect(box, target):
    """Expande [lon0,lon1,lat0,lat1] hasta Δlon/Δlat=target (sin recortar la región): mapas con
    dominios distintos comparten proporción → alturas iguales SIN distorsionar la geografía."""
    lon0, lon1, lat0, lat1 = map(float, box)
    dlon, dlat = lon1 - lon0, lat1 - lat0
    if dlon / dlat < target:                       # demasiado alto -> ensanchar lon
        need = target * dlat - dlon
        lon0 -= need / 2; lon1 += need / 2
        if lon0 < -180: lon1 += (-180 - lon0); lon0 = -180.0
        if lon1 > 180: lon0 -= (lon1 - 180); lon1 = 180.0
    else:                                          # demasiado ancho -> subir lat
        need = dlon / target - dlat
        lat0 -= need / 2; lat1 += need / 2
        lat0 = max(lat0, -89.0); lat1 = min(lat1, 89.0)
    return [lon0, lon1, lat0, lat1]


def crop_aspect(box, target):
    """Recorta [lon0,lon1,lat0,lat1] hasta Δlon/Δlat=target SIN salir de los datos: encoge la
    dimensión sobrante y centra → aspect común (alturas iguales) sin huecos ni distorsión."""
    lon0, lon1, lat0, lat1 = map(float, box)
    dlon, dlat = lon1 - lon0, lat1 - lat0
    if dlon / dlat > target:                       # demasiado ancho -> encoger lon
        new = target * dlat; c = (lon0 + lon1) / 2
        lon0, lon1 = c - new / 2, c + new / 2
    else:                                          # demasiado alto -> encoger lat
        new = dlon / target; c = (lat0 + lat1) / 2
        lat0, lat1 = c - new / 2, c + new / 2
    return [lon0, lon1, lat0, lat1]


def panel_label(ax, lab, *, loc="upper left", size=13):
    """Letra de panel '(x)' dentro de una esquina del eje, con fondo blanco."""
    x, ha = (0.025, "left") if "left" in loc else (0.975, "right")
    y, va = (0.95, "top") if "upper" in loc else (0.06, "bottom")
    ax.text(x, y, f"({lab})", transform=ax.transAxes, va=va, ha=ha,
            fontsize=size, fontweight="bold", zorder=10,
            bbox=dict(boxstyle="square,pad=0.2", fc="white", ec="0.4", alpha=1.0))


def plot_field(ax, da: xr.DataArray, *, kind="precip", vmax=None, levels=None,
               cmap=None, contourf=True):
    """Campo 2-D (lat, lon) divergente centrado en cero. Devuelve el mappable."""
    cmap = cmap or CMAP.get(kind, "RdBu_r")
    a = da.transpose("lat", "lon")
    if vmax is None:
        vmax = float(np.nanmax(np.abs(a.values)))
        vmax = vmax if vmax > 0 else 1.0
    if contourf:
        if levels is None:
            levels = np.linspace(-vmax, vmax, 13)
        m = ax.contourf(a.lon, a.lat, a.values, levels=levels, cmap=cmap,
                        extend="both", transform=PROJ)
    else:
        m = ax.pcolormesh(a.lon, a.lat, a.values, vmin=-vmax, vmax=vmax,
                          cmap=cmap, shading="auto", transform=PROJ)
    return m


def stipple(ax, sig: xr.DataArray, *, marker=".", size=3, color="k", step=1):
    """Puntos donde `sig` es finito (significativo). No oculta el campo de fondo."""
    a = sig.transpose("lat", "lon")
    lon, lat = np.meshgrid(a.lon.values, a.lat.values)
    mask = np.isfinite(a.values)
    if step > 1:
        sub = np.zeros_like(mask)
        sub[::step, ::step] = True
        mask = mask & sub
    ax.scatter(lon[mask], lat[mask], s=size, c=color, marker=marker,
               linewidths=0, transform=PROJ, zorder=5)


def nice_round(x, sig=1):
    """Redondea `x` a `sig` cifras significativas (valor 'bonito' para una flecha de referencia)."""
    if not np.isfinite(x) or x <= 0:
        return 1.0
    e = np.floor(np.log10(x))
    return float(np.round(x / 10 ** e, sig - 1) * 10 ** e)


def quiver_field(ax, px, py, *, step=2, scale=None, width=0.006, color="k", zorder=5):
    """Quiver de un campo vectorial (px, py) submuestreado cada `step` puntos.

    `scale` en unidades de anchura del eje (matplotlib `scale_units='width'`): una flecha de módulo
    m mide m/scale anchuras de eje. Si es None se usa 15×|máx| del panel (escala propia). Para que
    varios paneles sean comparables, pasar la MISMA `scale` a todos (y una flecha de referencia
    con `quiver_key`). Devuelve (Q, mag_max).
    """
    px = px.transpose("lat", "lon"); py = py.transpose("lat", "lon")
    LON, LAT = np.meshgrid(px.lon.values, px.lat.values)
    U, V = px.values, py.values
    sl = (slice(None, None, step), slice(None, None, step))
    LON, LAT, U, V = LON[sl], LAT[sl], U[sl], V[sl]
    ok = np.isfinite(U) & np.isfinite(V)
    LON, LAT, U, V = (a[ok] for a in (LON, LAT, U, V))
    mag = float(np.nanmax(np.hypot(U, V))) if U.size else 0.0
    if scale is None:
        scale = mag * 15 if mag > 0 else None
    Q = ax.quiver(LON, LAT, U, V, color=color, transform=PROJ, scale=scale,
                  scale_units="width", width=width, zorder=zorder)
    return Q, mag


def quiver_key(ax, Q, ref, label, *, scale, loc="lower right", size=8.5,
               box_w=0.36, box_h=0.16, pad=0.015):
    """Flecha de referencia (quiverkey) de módulo `ref` sobre un recuadro blanco en una esquina.

    `scale` debe ser la misma que se pasó a `quiver_field` (fija la longitud de la flecha:
    ref/scale anchuras de eje). `label` admite '\\n' (dos líneas: valor y unidades).
    """
    import matplotlib.patches as mpatches
    x0 = 1 - pad - box_w if "right" in loc else pad
    y0 = 1 - pad - box_h if "upper" in loc else pad
    ax.add_patch(mpatches.Rectangle((x0, y0), box_w, box_h, transform=ax.transAxes,
                                    fc="white", ec="0.4", lw=0.8, zorder=8))
    alen = ref / scale                                   # longitud de la flecha (fracción de anchura)
    # labelpos='E' ancla la PUNTA de la flecha en (X, Y) y pone la etiqueta a su derecha
    ax.quiverkey(Q, x0 + 0.02 + alen, y0 + box_h / 2, ref, label, labelpos="E",
                 coordinates="axes", labelsep=0.05, fontproperties={"size": size}, zorder=9)


def region_box(ax, box, *, ec="k", lw=1.3, ls="-"):
    """Dibuja la caja [lon0, lon1, lat0, lat1] de una región."""
    import matplotlib.patches as mpatches
    lon0, lon1, lat0, lat1 = box
    ax.add_patch(mpatches.Rectangle((lon0, lat0), lon1 - lon0, lat1 - lat0,
                                    fill=False, edgecolor=ec, linewidth=lw,
                                    linestyle=ls, transform=PROJ, zorder=6))


def fmt_cbar(cb, *, decimals=1, nticks=5):
    """Formatea los ticks de una colorbar a `decimals` cifras (3 decimales es ilegible)."""
    from matplotlib.ticker import FormatStrFormatter, MaxNLocator
    cb.locator = MaxNLocator(nbins=nticks, symmetric=True)
    cb.formatter = FormatStrFormatter(f"%.{decimals}f")
    cb.update_ticks()
    return cb


def shared_colorbar(fig, mappable, axes, *, label="", decimals=1, **kw):
    """Colorbar compartida para un conjunto de ejes."""
    cb = fig.colorbar(mappable, ax=axes, fraction=kw.pop("fraction", 0.025),
                      pad=kw.pop("pad", 0.02), **kw)
    cb.set_label(label, size=9)
    cb.ax.tick_params(labelsize=8)
    fmt_cbar(cb, decimals=decimals)
    return cb
