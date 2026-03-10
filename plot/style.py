"""
Centralised matplotlib style for the potential-field-solver plots.

Edit the values in STYLE (and SAVEFIG_KW) to change the look of every
plot produced by the CLI scripts.  No other file needs to be touched.

How it works
------------
Call ``apply_style()`` once at the top of any script that creates figures
(all CLI entry-points already do this).  The function pushes STYLE into
matplotlib's global rcParams, so every subsequent figure and axes object
picks up these settings automatically.

Quick-reference of commonly changed settings
--------------------------------------------

FONTS
  "font.family"             "sans-serif" | "serif" | "monospace"
  "font.sans-serif"         list of font names tried in order, e.g.
                              ["Helvetica Neue", "Arial", "DejaVu Sans"]
  "font.size"               base size in points; tick labels inherit from this
  "axes.titlesize"          axes title size  (points or "large", "x-large" …)
  "axes.labelsize"          x/y axis label size
  "legend.fontsize"         legend entry size
  "figure.titlesize"        fig.suptitle() size

LINES & MARKERS
  "lines.linewidth"         default line width in points
  "lines.markersize"        default marker diameter in points

AXES & SPINES
  "axes.spines.top"         False → hide top spine (cleaner look)
  "axes.spines.right"       False → hide right spine

TICKS
  "xtick.direction"         "in" | "out" | "inout"
  "xtick.minor.visible"     show minor ticks

GRID
  "axes.grid"               show grid by default
  "grid.linestyle"          "--" | "-" | ":"
  "grid.alpha"              grid transparency [0, 1]

FIGURE
  "figure.dpi"              screen-rendering DPI (does not affect saved files)
  "figure.autolayout"       automatic tight_layout after every plot

COLOUR CYCLE
  "axes.prop_cycle"         sequence of default line/marker colours
"""
import matplotlib as mpl
import matplotlib.pyplot as plt

# ---------------------------------------------------------------------------
# Style settings — edit values here
# ---------------------------------------------------------------------------

STYLE: dict = {
    # --- Fonts ---
    "font.family":              "sans-serif",
    "font.sans-serif":          ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
    "font.size":                11,
    "axes.titlesize":           13,
    "axes.titleweight":         "bold",
    "axes.labelsize":           11,
    "xtick.labelsize":          10,
    "ytick.labelsize":          10,
    "legend.fontsize":          10,
    "legend.title_fontsize":    10,
    "figure.titlesize":         14,
    "figure.titleweight":       "bold",

    # --- Math text ---
    # "dejavusans" matches the sans-serif body font
    # Switch to "stixsans" or "cm" for a more traditional LaTeX look
    "mathtext.fontset":         "stixsans",

    # --- Lines & markers ---
    "lines.linewidth":          1.8,
    "lines.markersize":         6,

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

    # --- Grid ---
    "axes.grid":                True,
    "grid.linestyle":           "--",
    "grid.linewidth":           0.5,
    "grid.alpha":               0.4,
    "grid.color":               "gray",

    # --- Legend ---
    "legend.framealpha":        0.9,
    "legend.edgecolor":         "0.8",
    "legend.borderpad":         0.5,

    # --- Figure ---
    "figure.dpi":               110,
    "figure.autolayout":        True,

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
# savefig keyword arguments
# Used by all CLI --save paths so that DPI is controlled from one place.
# ---------------------------------------------------------------------------

SAVEFIG_KW: dict = {
    "dpi":         150,
    "bbox_inches": "tight",
}


def apply_style() -> None:
    """Push STYLE into matplotlib's global rcParams."""
    plt.rcParams.update(STYLE)
