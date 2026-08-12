"""
Shared CLI fragments for the plotting scripts.

Every entry-point script declares its common flags through these helpers so
defaults and help text can't drift between scripts, and finishes with
:func:`finish` so the save-vs-show behaviour is decided in one place.
"""
import matplotlib.pyplot as plt

from .style import save_figure


def add_map_args(p, *, cmap_note: str = ""):
    """Add the 2D/3D map options: --view, --cmap, --levels, --projection."""
    p.add_argument("--view", default="3d", choices=["2d", "3d"],
                   help="2d = lat/lon map, 3d = sphere scatter (default: 3d)")
    p.add_argument("--cmap", default=None,
                   help="Matplotlib colormap (default: RdBu_r"
                        f"{cmap_note})")
    p.add_argument("--levels", type=int, default=20,
                   help="Contour levels for --view 2d (default: 20)")
    p.add_argument("--projection", default="mollweide",
                   choices=["latlon", "mollweide", "hammer"],
                   help="Map projection for --view 2d (default: mollweide)")


def add_title_args(p, *, exact_flag: bool = True):
    """Add the title-metadata options: --grid, --bc (and optionally --exact)."""
    p.add_argument("--grid", default=None, metavar="TYPE",
                   help="Grid type to show in the title (e.g. 'icosahedral', "
                        "'uniform'). Omit to leave the grid type out of the "
                        "title.")
    p.add_argument("--bc", default=None, metavar="TYPE",
                   help="Boundary-condition / potential type to show in the "
                        "title (e.g. 'Dipole'). Omit to leave it out of the "
                        "title.")
    if exact_flag:
        p.add_argument("--exact", action="store_true",
                       help="Mark the title as showing the exact (reference) "
                            "field and drop the point count")


def add_save_arg(p):
    """Add the --save option."""
    p.add_argument("--save", default=None, metavar="FILE",
                   help="Save figure to FILE instead of showing it. No "
                        "extension -> PDF (vector) or PNG when the plot is "
                        "a dense 3D scatter")


def resolve_cmap(cmap: str | None, default: str = "RdBu_r") -> str:
    """The user's --cmap if given, else the plot type's default."""
    return cmap or default


def finish(fig, save: str | None, raster: bool = False) -> None:
    """Save the figure via save_figure() when --save was given, else show it."""
    if save:
        out = save_figure(fig, save, raster=raster)
        print(f"Saved to {out}")
    else:
        plt.show()
