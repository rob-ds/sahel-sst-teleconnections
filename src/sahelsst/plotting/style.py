"""Print typesetting shared by the manuscript figures.

Every figure is drawn at its final printed size, so a nominal font size or line width is the
printed one: no reduction factor between the PNG and the page. The targets follow the journal
(Advances in Atmospheric Sciences): ~9 pt Arial, lines >= 0.2 pt, 300-600 dpi at final size.

    from sahelsst.plotting import style as ST
    ST.apply()                                   # once, before creating figures
    fig = plt.figure(figsize=ST.size(ST.FULL_W, 95))
    ...
    ST.save(fig, out, dpi=args.dpi)              # width fitted to ST.FULL_W, 500 dpi

Sizes are in points; widths and heights of the figure in inches (use `mm()` to convert).
"""
from __future__ import annotations

from pathlib import Path

import matplotlib as mpl
from matplotlib import font_manager

MM = 1 / 25.4
FULL_W = 160 * MM                 # full page width (6.30 in)
SINGLE_W = 85 * MM                # single column (3.35 in)
MAX_H = 230 * MM                  # tallest figure that fits the page with its caption
DPI = 500                         # raster resolution at final size

# fonts (pt), never below FS_MIN anywhere
FS_MIN = 7.0
FS_TICK = 7.0                     # tick labels, colorbar ticks, map gridline labels
FS_ANNOT = 7.0                    # in-panel annotations, cell values, legends
FS_LEGEND = 7.0
FS_LABEL = 8.0                    # axis and colorbar labels, panel text
FS_TITLE = 8.5                    # panel titles (basin names, column headers)
FS_LETTER = 9.5                   # panel letters, bold

# lines (pt), never below LW_MIN anywhere
LW_MIN = 0.25
LW_GRID = 0.35                    # map gridlines, reference lines in grey
LW_HATCH = 0.4                    # hatching (ACC gate)
LW_FRAME = 0.6                    # axes frames, colorbar outline, ticks (colorbar dividers = half)
LW_COAST = 0.45                   # coastlines
LW_EDGE = 0.45                    # marker edges, box edges
LW_LINE = 0.9                     # data lines

FONT_CANDIDATES = ("Arial", "Helvetica", "Liberation Sans", "DejaVu Sans")


def mm(x: float) -> float:
    """Millimetres to inches."""
    return x * MM


def size(width: float, height_mm: float) -> tuple[float, float]:
    """figsize = (width in inches, height given in mm)."""
    return (width, height_mm * MM)


def font_family() -> str:
    """First installed family of FONT_CANDIDATES (Liberation Sans has Arial's metrics)."""
    for fam in FONT_CANDIDATES:
        try:
            font_manager.findfont(font_manager.FontProperties(family=fam),
                                  fallback_to_default=False)
            return fam
        except ValueError:
            continue
    return "DejaVu Sans"


def apply() -> str:
    """Sets the shared rcParams. Returns the font family in use."""
    fam = font_family()
    mpl.rcParams.update({
        # a list, so that glyphs missing in `fam` (∌, ≥, ...) fall back to DejaVu Sans
        "font.family": [fam, "DejaVu Sans"],
        "font.sans-serif": [fam, "DejaVu Sans"],
        "mathtext.fontset": "custom",
        "mathtext.rm": fam, "mathtext.it": f"{fam}:italic", "mathtext.bf": f"{fam}:bold",
        "mathtext.sf": fam, "mathtext.fallback": "cm",
        "font.size": FS_LABEL,
        "axes.titlesize": FS_TITLE, "axes.labelsize": FS_LABEL,
        "axes.titlepad": 3.0, "axes.labelpad": 2.5,
        "xtick.labelsize": FS_TICK, "ytick.labelsize": FS_TICK,
        "legend.fontsize": FS_LEGEND, "legend.title_fontsize": FS_LEGEND,
        "figure.titlesize": FS_TITLE,
        "axes.linewidth": LW_FRAME, "patch.linewidth": LW_EDGE,
        "lines.linewidth": LW_LINE, "lines.markeredgewidth": LW_EDGE,
        "lines.markersize": 4.0,
        "hatch.linewidth": LW_HATCH, "grid.linewidth": LW_GRID,
        "xtick.major.width": LW_FRAME, "ytick.major.width": LW_FRAME,
        "xtick.minor.width": 0.4, "ytick.minor.width": 0.4,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "xtick.minor.size": 1.5, "ytick.minor.size": 1.5,
        "xtick.major.pad": 2.0, "ytick.major.pad": 2.0,
        "errorbar.capsize": 0,
        "legend.frameon": False, "legend.handlelength": 1.6, "legend.borderaxespad": 0.3,
        "savefig.dpi": DPI, "savefig.pad_inches": 0.02,
    })
    return fam


def panel_letter(ax, letter: str, *, x: float = 0.02, y: float = 0.975, ha: str = "left",
                 va: str = "top", box: bool = True, **kw):
    """'(a)' in a corner of `ax`, bold, FS_LETTER, on a white box (as the old figures)."""
    bbox = (dict(boxstyle="square,pad=0.18", fc="white", ec="0.4", lw=LW_EDGE)
            if box else None)
    return ax.text(x, y, f"({letter})", transform=ax.transAxes, ha=ha, va=va,
                   fontsize=FS_LETTER, fontweight="bold", zorder=10, bbox=bbox, **kw)


def fit_width(fig, width: float = FULL_W, *, pad: float = 0.02, tol: float = 0.1 * MM,
              iters: int = 8) -> None:
    """Rescales figsize (keeping its aspect) until the tight bounding box, plus `pad` on each
    side, is `width` inches wide. Fonts and lines keep their size in points, so the result is
    drawn at final size whatever the layout overhang (legends below, labels outside)."""
    def tight_w():
        fig.canvas.draw()
        return fig.get_tightbbox(fig.canvas.get_renderer()).width + 2 * pad
    w0, h0 = fig.get_size_inches()
    aspect = h0 / w0
    t0 = tight_w()
    if abs(t0 - width) < tol:
        return
    w1 = w0 + (width - t0)                       # secant on tight width vs figure width
    for _ in range(iters):
        fig.set_size_inches(w1, aspect * w1)
        t1 = tight_w()
        if abs(t1 - width) < tol:
            return
        slope = (t1 - t0) / (w1 - w0) if w1 != w0 else 1.0
        slope = slope if slope > 0.2 else 1.0
        w0, t0, w1 = w1, t1, w1 + (width - t1) / slope
    print(f"WARNING: fit_width did not converge ({t1 / MM:.1f} mm for {width / MM:.1f} mm)")


def save(fig, path, *, width: float = FULL_W, dpi: float = DPI, pad: float = 0.02,
         fit: bool = True) -> Path:
    """Fits the figure to `width` (see fit_width) and saves it with a tight bounding box.
    Warns when the result is taller than MAX_H."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.set_dpi(dpi)                 # measure the layout as it will be rasterised
    if fit:
        fit_width(fig, width, pad=pad)
    fig.savefig(path, dpi=dpi, bbox_inches="tight", pad_inches=pad)
    bb = fig.get_tightbbox(fig.canvas.get_renderer())
    h = bb.height + 2 * pad
    if h > MAX_H + 0.5 * MM:
        print(f"WARNING: {path.name} is {h / MM:.0f} mm tall (> {MAX_H / MM:.0f} mm)")
    print(f"OK -> {path}  ({(bb.width + 2 * pad) / MM:.0f} x {h / MM:.0f} mm, {dpi:g} dpi)")
    return path
