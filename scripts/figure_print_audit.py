#!/usr/bin/env python
"""Measures what each saved figure prints: size, smallest font, thinnest line, dpi, file size.

Runs a figure script with `Figure.savefig` instrumented. After every real save, the figure is
rendered once more (to memory) through an Agg renderer that records each text run and each
stroke it actually draws, with the artist that drew it. Since the figures are drawn at final
size, the recorded points are the printed points. One JSON line per saved file goes to
--report; a summary is printed.

    python scripts/figure_print_audit.py --report audit.jsonl -- \\
        scripts/25_meanstate_bias_map.py --out-dir figures/submission

What counts:
  fonts  - every non-empty text run drawn (tick labels, gridline labels, annotations, ...),
           at its nominal size; mathtext sub/superscripts are drawn at 70 % of it and are
           reported apart (`min_font_script`).
  lines  - every stroke with width > 0 and a visible colour: lines, patch and box edges,
           marker edges (ticks included), collection edges (coastlines, gridlines, contours),
           and hatching (`hatch.linewidth` of the hatched artist).
"""
from __future__ import annotations

import argparse
import io
import json
import os
import runpy
import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib.backends.backend_agg import RendererAgg
from matplotlib.figure import Figure
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
MM = 25.4

_REC: dict | None = None
_STACK: list[str] = []


def _ctx() -> str:
    return " > ".join(_STACK[-2:]) if _STACK else "?"


def _visible(rgba) -> bool:
    return rgba is not None and len(rgba) == 4 and rgba[3] > 0


def _font(size, text, script=False):
    key = "script" if script else "font"
    if _REC is not None:
        _REC[key].append((float(size), text[:40], _ctx()))


def _line(width, kind):
    if _REC is not None and width > 0:
        _REC["line"].append((float(width), kind, _ctx()))


def _hatch(gc):
    if gc.get_hatch():
        _line(gc.get_hatch_linewidth(), "hatch")


# draw_text / draw_path are Python methods of RendererAgg; draw_markers and
# draw_path_collection are bound per instance to the C++ renderer in _update_methods, so they
# are wrapped there.
_orig = {k: getattr(RendererAgg, k) for k in ("draw_text", "draw_path", "_update_methods")}


def draw_text(self, gc, x, y, s, prop, angle, ismath=False, mtext=None):
    if s and s.strip():
        size = prop.get_size_in_points()
        _font(size, s)
        if ismath and ("_" in s or "^" in s):
            _font(0.7 * size, s, script=True)
    return _orig["draw_text"](self, gc, x, y, s, prop, angle, ismath, mtext)


def draw_path(self, gc, path, transform, rgbFace=None):
    if gc.get_linewidth() > 0 and _visible(gc.get_rgb()):
        _line(gc.get_linewidth(), "path")
    _hatch(gc)
    return _orig["draw_path"](self, gc, path, transform, rgbFace)


def _update_methods(self):
    _orig["_update_methods"](self)
    c_markers, c_coll = self.draw_markers, self.draw_path_collection

    def draw_markers(gc, marker_path, marker_trans, path, trans, rgbFace=None):
        if gc.get_linewidth() > 0 and _visible(gc.get_rgb()):
            _line(gc.get_linewidth(), "marker edge")
        return c_markers(gc, marker_path, marker_trans, path, trans, rgbFace)

    def draw_path_collection(gc, *args, **kw):
        edgecolors, linewidths = args[6], args[7]
        if len(edgecolors):
            for i, lw in enumerate(linewidths if len(linewidths) else [gc.get_linewidth()]):
                if lw > 0 and _visible(tuple(edgecolors[i % len(edgecolors)])):
                    _line(lw, "collection edge")
        _hatch(gc)
        return c_coll(gc, *args, **kw)

    self.draw_markers, self.draw_path_collection = draw_markers, draw_path_collection


def _label(a) -> str:
    name = type(a).__name__
    for get in ("get_label", "get_text"):
        f = getattr(a, get, None)
        try:
            v = f() if f else ""
        except TypeError:                         # e.g. ContourSet.get_text(lev, fmt)
            v = ""
        if isinstance(v, str) and v and not v.startswith("_"):
            return f"{name}[{v[:25]}]"
    ax = getattr(a, "axes", None)
    if hasattr(ax, "get_title") and ax is not a and ax.get_title():
        return f"{name}@{ax.get_title()[:20]}"
    return name


def _wrap(fig):
    wrapped = []
    for a in fig.findobj():
        draw = a.draw
        lab = _label(a)

        def d(renderer, *args, _draw=draw, _lab=lab, **kw):
            _STACK.append(_lab)
            try:
                return _draw(renderer, *args, **kw)
            finally:
                _STACK.pop()
        a.draw = d
        wrapped.append(a)
    return wrapped


def audit(fig, dpi) -> dict:
    """Renders `fig` to memory with the recording renderer; returns the raw records."""
    global _REC
    _REC = {"font": [], "script": [], "line": []}
    for k in _orig:
        setattr(RendererAgg, k, globals()[k])
    wrapped = _wrap(fig)
    fig.canvas.__dict__.pop("renderer", None)     # force a fresh renderer (hooked methods)
    fig.canvas._lastKey = None
    try:
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            fig.savefig(io.BytesIO(), format="png", dpi=dpi, bbox_inches="tight",
                        pad_inches=0.02, _audit=True)
        _REC["missing_glyphs"] = sorted({str(x.message)[:60] for x in w
                                         if "missing from" in str(x.message)})
    finally:
        for k, f in _orig.items():
            setattr(RendererAgg, k, f)
        for a in wrapped:
            a.__dict__.pop("draw", None)
    rec, _REC = _REC, None
    return rec


def summarise(path: Path, rec: dict, dpi) -> dict:
    im = Image.open(path)
    wpx, hpx = im.size
    fig_w = wpx / dpi                       # printed width when placed at 100 %
    meta = im.info.get("dpi", (None,))[0]
    fonts = sorted(rec["font"])
    lines = sorted(rec["line"])
    out = {
        "file": path.name,
        "width_mm": round(fig_w * MM, 1), "height_mm": round(hpx / dpi * MM, 1),
        "px": f"{wpx}x{hpx}", "dpi": round(wpx / fig_w),
        "png_dpi_tag": round(meta) if meta else None, "bytes": path.stat().st_size,
        "min_font_pt": fonts[0][0] if fonts else None,
        "min_font_where": f"'{fonts[0][1]}' ({fonts[0][2]})" if fonts else None,
        "n_text_below_7": sum(f[0] < 6.95 for f in fonts),
        "min_font_script": min(rec["script"])[0] if rec["script"] else None,
        "min_line_pt": lines[0][0] if lines else None,
        "min_line_where": f"{lines[0][1]} ({lines[0][2]})" if lines else None,
        "n_lines_below_0.25": sum(w < 0.249 for w, *_ in lines),
        "min_hatch_pt": min((w for w, k, _ in lines if k == "hatch"), default=None),
        "missing_glyphs": rec.get("missing_glyphs", []),
        "below_7": sorted({f"{s:.1f} '{t}' ({c})" for s, t, c in fonts if s < 6.95})[:12],
    }
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--report", type=Path, required=True, help="JSON lines, appended")
    ap.add_argument("script", type=Path)
    ap.add_argument("args", nargs=argparse.REMAINDER)
    a = ap.parse_args()
    args = [x for x in a.args if x != "--"]

    orig_save = Figure.savefig

    def savefig(self, fname, *pargs, _audit=False, **kw):
        if _audit:
            return orig_save(self, fname, *pargs, **kw)
        res = orig_save(self, fname, *pargs, **kw)
        if isinstance(fname, (str, os.PathLike)) and str(fname).endswith(".png"):
            dpi = kw.get("dpi") or matplotlib.rcParams["savefig.dpi"]
            s = summarise(Path(fname), audit(self, dpi), dpi)
            with open(a.report, "a") as fh:
                fh.write(json.dumps(s) + "\n")
            print(f"AUDIT {s['file']}: {s['width_mm']} x {s['height_mm']} mm, "
                  f"{s['dpi']} dpi, {s['bytes'] / 1e6:.2f} MB | font min {s['min_font_pt']} pt "
                  f"{s['min_font_where']} | line min {s['min_line_pt']:.3g} pt "
                  f"{s['min_line_where']} | below 7 pt: {s['n_text_below_7']}, lines < 0.25: "
                  f"{s['n_lines_below_0.25']}, missing glyphs: {len(s['missing_glyphs'])}")
        return res

    Figure.savefig = savefig
    sys.argv = [str(a.script)] + args
    sys.path.insert(0, str(a.script.resolve().parent))
    try:
        runpy.run_path(str(a.script), run_name="__main__")
    except SystemExit as e:
        return int(e.code or 0)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
