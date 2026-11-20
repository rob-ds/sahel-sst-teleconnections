"""Map helpers (cartopy) shared by diagnostic and manuscript figures.

Common machinery: axes with coastlines/gridlines, divergent field centred on zero, significance
stippling (the pattern is not hidden: M1 measures the shape), region boxes and shared
colorbar. Style conventions (agreed 2026-06-17): precip → BrBG (wet green / dry brown),
SST → RdBu_r; significance = stippling; PlateCarree projection (regional; the pan-tropical
PAC mechanism will use a wide extent).
"""
from __future__ import annotations

import argparse
from pathlib import Path

import cartopy.crs as ccrs
import cartopy.feature as cfeature
import numpy as np
import xarray as xr

from sahelsst.plotting import style as STY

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


# palettes by field type
CMAP = {"precip": "BrBG", "sst": "RdBu_r", "msl": "RdBu_r", "wind": "RdBu_r"}
PROJ = ccrs.PlateCarree()


def make_map_ax(ax, extent=None, *, coast_lw=STY.LW_COAST, land=False, gridlines=True,
                labels_left=True, labels_bottom=True, label_size=STY.FS_TICK):
    """Configures a cartopy axis: coastlines, (land), extent and labelled gridlines."""
    ax.add_feature(cfeature.COASTLINE, linewidth=coast_lw)
    if land:
        ax.add_feature(cfeature.LAND, facecolor="0.9", zorder=0)
    if extent is not None:
        ax.set_extent(extent, crs=PROJ)
    if gridlines:
        gl = ax.gridlines(draw_labels=True, linewidth=STY.LW_GRID, color="0.6", alpha=0.6)
        gl.top_labels = False
        gl.right_labels = False
        gl.left_labels = labels_left
        gl.bottom_labels = labels_bottom
        gl.xlabel_style = gl.ylabel_style = {"size": label_size}
    return ax


def pad_aspect(box, target):
    """Expands [lon0,lon1,lat0,lat1] up to Δlon/Δlat=target (without cropping the region): maps
    with different domains share proportions → equal heights WITHOUT distorting geography."""
    lon0, lon1, lat0, lat1 = map(float, box)
    dlon, dlat = lon1 - lon0, lat1 - lat0
    if dlon / dlat < target:                       # too tall -> widen lon
        need = target * dlat - dlon
        lon0 -= need / 2; lon1 += need / 2
        if lon0 < -180: lon1 += (-180 - lon0); lon0 = -180.0
        if lon1 > 180: lon0 -= (lon1 - 180); lon1 = 180.0
    else:                                          # too wide -> raise lat
        need = dlon / target - dlat
        lat0 -= need / 2; lat1 += need / 2
        lat0 = max(lat0, -89.0); lat1 = min(lat1, 89.0)
    return [lon0, lon1, lat0, lat1]


def crop_aspect(box, target):
    """Crops [lon0,lon1,lat0,lat1] down to Δlon/Δlat=target WITHOUT leaving the data: shrinks the
    excess dimension and centres → common aspect (equal heights) with no gaps or distortion."""
    lon0, lon1, lat0, lat1 = map(float, box)
    dlon, dlat = lon1 - lon0, lat1 - lat0
    if dlon / dlat > target:                       # too wide -> shrink lon
        new = target * dlat; c = (lon0 + lon1) / 2
        lon0, lon1 = c - new / 2, c + new / 2
    else:                                          # too tall -> shrink lat
        new = dlon / target; c = (lat0 + lat1) / 2
        lat0, lat1 = c - new / 2, c + new / 2
    return [lon0, lon1, lat0, lat1]


def panel_label(ax, lab, *, loc="upper left", size=STY.FS_LETTER):
    """Panel letter '(x)' inside a corner of the axis, on a white background. Returns the text."""
    x, ha = (0.025, "left") if "left" in loc else (0.975, "right")
    y, va = (0.95, "top") if "upper" in loc else (0.06, "bottom")
    return ax.text(x, y, f"({lab})", transform=ax.transAxes, va=va, ha=ha,
            fontsize=size, fontweight="bold", zorder=10,
            bbox=dict(boxstyle="square,pad=0.18", fc="white", ec="0.4", lw=STY.LW_EDGE,
                      alpha=1.0))


def plot_field(ax, da: xr.DataArray, *, kind="precip", vmax=None, levels=None,
               cmap=None, contourf=True):
    """2-D (lat, lon) divergent field centred on zero. Returns the mappable."""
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


def stipple(ax, sig: xr.DataArray, *, marker=".", size=1.5, color="k", step=1):
    """Dots where `sig` is finite (significant). Does not hide the background field."""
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
    """Rounds `x` to `sig` significant figures ('nice' value for a reference arrow)."""
    if not np.isfinite(x) or x <= 0:
        return 1.0
    e = np.floor(np.log10(x))
    return float(np.round(x / 10 ** e, sig - 1) * 10 ** e)


def quiver_field(ax, px, py, *, step=2, scale=None, width=0.006, color="k", zorder=5):
    """Quiver of a vector field (px, py) subsampled every `step` points.

    `scale` in axis-width units (matplotlib `scale_units='width'`): an arrow of magnitude m
    measures m/scale axis widths. If None, 15×|max| of the panel is used (own scale). To make
    several panels comparable, pass the SAME `scale` to all (plus a reference arrow with
    `quiver_key`). Returns (Q, mag_max).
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


def quiver_key(ax, Q, ref, label, *, scale, loc="lower right", size=STY.FS_ANNOT,
               box_w=0.36, box_h=0.16, pad=0.015):
    """Reference arrow (quiverkey) of magnitude `ref` on a white box in a corner.

    `scale` must be the same one passed to `quiver_field` (sets the arrow length: ref/scale
    axis widths). `label` accepts '\\n' (two lines: value and units).
    """
    import matplotlib.patches as mpatches
    x0 = 1 - pad - box_w if "right" in loc else pad
    y0 = 1 - pad - box_h if "upper" in loc else pad
    ax.add_patch(mpatches.Rectangle((x0, y0), box_w, box_h, transform=ax.transAxes,
                                    fc="white", ec="0.4", lw=STY.LW_EDGE, zorder=8))
    alen = ref / scale                                   # arrow length (fraction of width)
    # labelpos='E' anchors the arrow TIP at (X, Y) and puts the label to its right
    ax.quiverkey(Q, x0 + 0.02 + alen, y0 + box_h / 2, ref, label, labelpos="E",
                 coordinates="axes", labelsep=0.05, fontproperties={"size": size}, zorder=9)


def region_box(ax, box, *, ec="k", lw=1.0, ls="-"):
    """Draws the [lon0, lon1, lat0, lat1] box of a region."""
    import matplotlib.patches as mpatches
    lon0, lon1, lat0, lat1 = box
    ax.add_patch(mpatches.Rectangle((lon0, lat0), lon1 - lon0, lat1 - lat0,
                                    fill=False, edgecolor=ec, linewidth=lw,
                                    linestyle=ls, transform=PROJ, zorder=6))


def fmt_cbar(cb, *, decimals=1, nticks=5):
    """Formats colorbar ticks to `decimals` figures (3 decimals is illegible)."""
    from matplotlib.ticker import FormatStrFormatter, MaxNLocator
    cb.locator = MaxNLocator(nbins=nticks, symmetric=True)
    cb.formatter = FormatStrFormatter(f"%.{decimals}f")
    cb.update_ticks()
    return cb


def shared_colorbar(fig, mappable, axes, *, label="", decimals=1, **kw):
    """Shared colorbar for a set of axes."""
    cb = fig.colorbar(mappable, ax=axes, fraction=kw.pop("fraction", 0.025),
                      pad=kw.pop("pad", 0.02), **kw)
    cb.set_label(label, size=STY.FS_LABEL)
    cb.ax.tick_params(labelsize=STY.FS_TICK, width=STY.LW_FRAME, length=2)
    cb.outline.set_linewidth(STY.LW_FRAME)
    fmt_cbar(cb, decimals=decimals)
    return cb
