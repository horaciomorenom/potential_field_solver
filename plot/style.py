"""
Centralised matplotlib style for the potential-field-solver plots.

This module is the single source of truth for the *journal-ready* look of
every figure produced by the CLI scripts.  Edit the values in STYLE (and the
width / savefig constants) to change the look of all plots — no other file
needs to be touched.

How it works
------------
Call ``apply_style()`` once at the top of any script that creates figures
(all CLI entry-points already do this).  The function pushes STYLE into
matplotlib's global rcParams, so every subsequent figure and axes object
picks up these settings automatically.  Text is rendered with matplotlib's
built-in mathtext (Computer Modern look) — no external LaTeX toolchain is
needed; see the ``text.usetex`` comment in STYLE.

Sizing figures
--------------
Journals lay out figures at fixed column widths.  Size every figure to one of
the presets so the saved PDF is used at 100 % scale and the fonts come out at
exactly the point sizes set below:

    from style import WIDTH_1COL, WIDTH_2COL, figsize
    fig, ax = plt.subplots(figsize=figsize(WIDTH_1COL))        # single column
    fig, ax = plt.subplots(figsize=figsize(WIDTH_2COL, 0.42))  # full width

Saving figures
-------------
Use ``save_figure()`` instead of ``fig.savefig`` so format and DPI are decided
in one place: line / contour plots default to **vector PDF**, dense 3-D
scatter plots default to **600-dpi PNG**.

    save_figure(fig, "convergence")        # -> convergence.pdf (vector)
    save_figure(fig, "sphere", raster=True)  # -> sphere.png (600 dpi)

Quick-reference of commonly changed settings
--------------------------------------------

FONTS
  "text.usetex"             True → render all text with an external LaTeX
                              toolchain (see caveats in the STYLE comment).
  "font.family"             "serif" | "sans-serif" | "monospace"
  "font.size"               base size in points; tick labels inherit from this
  "axes.titlesize"          axes title size
  "axes.labelsize"          x/y axis label size

LINES & MARKERS
  "lines.linewidth"         default line width in points
  "lines.markersize"        default marker diameter in points

AXES / TICKS / GRID
  "axes.spines.top/right"   False → hide spine (cleaner look)
  "xtick.direction"         "in" | "out" | "inout"
  "axes.grid"               show background grid (off for a clean journal look)

OUTPUT
  WIDTH_1COL / WIDTH_2COL   target figure widths in inches
  RASTER_DPI                DPI for raster (PNG) output
"""
import os

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

# ---------------------------------------------------------------------------
# Figure-width presets (inches)
# A typical two-column journal page has a ~3.4" single column and a ~7.0"
# text width.  Adjust to match your target journal's author guidelines.
# ---------------------------------------------------------------------------

WIDTH_1COL: float = 3.4   # single-column figure width
WIDTH_2COL: float = 7.0   # full text-width figure width

# Default DPI for raster output (PNG); journals want >=300, 600 for line art.
RASTER_DPI: int = 600


def figsize(width: float = WIDTH_1COL, aspect: float = 0.72) -> tuple[float, float]:
    """Return a (width, height) tuple. ``aspect`` is height / width."""
    return (width, width * aspect)


# ---------------------------------------------------------------------------
# Style settings — edit values here
# ---------------------------------------------------------------------------

STYLE: dict = {
    # --- Text rendering ---
    # Real LaTeX (usetex=True) invokes an external latex+dvipng toolchain per
    # unique string and caches the rendered bitmaps on disk; a corrupted cache
    # entry silently drops glyphs (e.g. minus signs) without erroring. Using
    # Matplotlib's built-in mathtext avoids that external dependency entirely.
    "text.usetex":              False,

    # --- Fonts ---
    "font.family":              "serif",
    "font.serif":               ["Computer Modern Roman", "Times", "DejaVu Serif"],
    "font.size":                9,
    "axes.titlesize":           10,
    "axes.titleweight":         "normal",
    "axes.labelsize":           9,
    "xtick.labelsize":          8,
    "ytick.labelsize":          8,
    "legend.fontsize":          8,
    "legend.title_fontsize":    8,
    "figure.titlesize":         10,
    "figure.titleweight":       "normal",

    # --- Math text (only used when text.usetex is disabled by fallback) ---
    "mathtext.fontset":         "cm",

    # --- Lines & markers ---
    "lines.linewidth":          1.2,
    "lines.markersize":         4.5,

    # --- Axes ---
    "axes.spines.top":          False,
    "axes.spines.right":        False,
    "axes.linewidth":           0.8,

    # --- Ticks ---
    "xtick.direction":          "in",
    "ytick.direction":          "in",
    "xtick.major.width":        0.8,
    "ytick.major.width":        0.8,
    "xtick.minor.visible":      True,
    "ytick.minor.visible":      True,
    "xtick.minor.width":        0.5,
    "ytick.minor.width":        0.5,

    # --- Grid (off for a clean journal look; enable per-plot if needed) ---
    "axes.grid":                False,
    "grid.linestyle":           "--",
    "grid.linewidth":           0.5,
    "grid.alpha":               0.4,
    "grid.color":               "gray",

    # --- Legend ---
    "legend.framealpha":        0.9,
    "legend.edgecolor":         "0.8",
    "legend.borderpad":         0.5,

    # --- Figure ---
    "figure.dpi":               110,        # screen rendering only
    "figure.autolayout":        True,

    # --- Vector-output font embedding (required by most journals) ---
    # Type 42 = TrueType embedded; avoids Type-3 fonts that fail preflight.
    "pdf.fonttype":             42,
    "ps.fonttype":              42,
    "svg.fonttype":             "none",

    # --- Default colour cycle ---
    # Ten colours from the Tableau palette (matplotlib's tab10).
    # Replace any entry with a hex colour, named colour, or RGB tuple.
    "axes.prop_cycle": mpl.cycler(color=[
        "#1f77b4",  # blue
        "#ff7f0e",  # orange
        "#2ca02c",  # green
        "#d62728",  # red
        "#9467bd",  # purple
        "#8c564b",  # brown
        "#e377c2",  # pink
        "#7f7f7f",  # gray
        "#bcbd22",  # olive
        "#17becf",  # cyan
    ]),
}

# ---------------------------------------------------------------------------
# savefig keyword arguments — used by save_figure() so DPI / bbox live here.
# ---------------------------------------------------------------------------

SAVEFIG_KW: dict = {
    "dpi":         RASTER_DPI,   # ignored for vector formats (PDF/SVG/EPS)
    "bbox_inches": "tight",
}

# File extensions that produce raster images.
_RASTER_EXTS = {".png", ".jpg", ".jpeg", ".tif", ".tiff"}


def apply_style() -> None:
    """Push STYLE into matplotlib's global rcParams."""
    plt.rcParams.update(STYLE)


def save_figure(fig, path: str, raster: bool = False):
    """Save ``fig`` to ``path`` with journal-appropriate format and DPI.

    Parameters
    ----------
    fig    : matplotlib Figure
    path   : output path. If it has no extension, ``.png`` is used when
             ``raster`` is True (dense 3-D scatter) and ``.pdf`` otherwise
             (vector line / contour plots).
    raster : hint for the default extension when ``path`` has none.

    Returns
    -------
    str : the final path actually written.
    """
    root, ext = os.path.splitext(path)
    if not ext:
        ext = ".png" if raster else ".pdf"
        path = root + ext

    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    kw = dict(SAVEFIG_KW)
    if ext.lower() not in _RASTER_EXTS:
        kw.pop("dpi", None)   # DPI is meaningless for vector output
    fig.savefig(path, **kw)
    return path


def add_reference_slope(ax, x, anchor_y, exponent: float,
                        label: str | None = None, **kw):
    """Draw a power-law reference line ``anchor_y * (x / x[0])**exponent``.

    Anchored to the first element of *x* so the line passes through
    ``(x[0], anchor_y)``.  Used for O(N^p) guide lines on log-log plots.
    Extra keyword arguments override the default dashed-gray styling.
    """
    x = np.asarray(x, dtype=float)
    style = {"linestyle": "--", "color": "gray", "linewidth": 0.8,
             "label": label}
    style.update(kw)
    ax.plot(x, anchor_y * (x / x[0]) ** exponent, **style)
