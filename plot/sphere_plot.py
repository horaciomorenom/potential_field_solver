"""3D sphere visualisation functions for potential-field-solver output."""
import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401 (registers 3d projection)
from matplotlib import cm

try:
    from .loader import GridData
except ImportError:
    from loader import GridData


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _make_ax(ax, figsize=(8, 7)):
    """Return an existing Axes3D or create one."""
    if ax is not None:
        return ax.get_figure(), ax
    fig = plt.figure(figsize=figsize)
    return fig, fig.add_subplot(111, projection="3d")


def plot_sphere_wireframe(ax, radius: float = 1.0, resolution: int = 20,
                          color: str = "lightgray", alpha: float = 0.15):
    """Draw a transparent reference sphere behind the grid points."""
    u = np.linspace(0, 2 * np.pi, resolution)
    v = np.linspace(0, np.pi, resolution)
    xs = radius * np.outer(np.cos(u), np.sin(v))
    ys = radius * np.outer(np.sin(u), np.sin(v))
    zs = radius * np.outer(np.ones_like(u), np.cos(v))
    ax.plot_wireframe(xs, ys, zs, color=color, alpha=alpha, linewidth=0.4)


# ---------------------------------------------------------------------------
# Main plot functions
# ---------------------------------------------------------------------------

def plot_grid_3d(data: GridData,
                 color: str = "steelblue",
                 point_size: float = 8.0,
                 wireframe: bool = True,
                 title: str = "Icosahedral grid",
                 ax=None):
    """
    Scatter-plot the grid points on the sphere.

    Parameters
    ----------
    data        : GridData from loader.load_grid()
    color       : uniform marker colour
    point_size  : marker size
    wireframe   : overlay a translucent reference sphere
    title       : axes title
    ax          : existing Axes3D to draw into (creates one if None)

    Returns
    -------
    fig, ax
    """
    fig, ax = _make_ax(ax)

    if wireframe:
        plot_sphere_wireframe(ax)

    ax.scatter(data.x, data.y, data.z,
               s=point_size, c=color, depthshade=True, zorder=3)

    ax.set_title(f"{title}\n({data.n} points)", fontsize=11)
    _style_sphere_axes(ax)
    return fig, ax


def plot_field_3d(data: GridData,
                  field: str = "area",
                  cmap: str = "viridis",
                  point_size: float = 12.0,
                  wireframe: bool = True,
                  title: str | None = None,
                  ax=None):
    """
    Scatter-plot grid points coloured by a scalar field.

    Parameters
    ----------
    data        : GridData from loader.load_grid()
    field       : field name to colour by ('area', 'potential', 'grad_x', …)
    cmap        : matplotlib colormap name
    point_size  : marker size
    wireframe   : overlay a translucent reference sphere
    title       : axes title (defaults to field name)
    ax          : existing Axes3D

    Returns
    -------
    fig, ax
    """
    fig, ax = _make_ax(ax)

    if wireframe:
        plot_sphere_wireframe(ax)

    values = data.field(field)
    sc = ax.scatter(data.x, data.y, data.z,
                    s=point_size, c=values, cmap=cmap,
                    depthshade=True, zorder=3)
    fig.colorbar(sc, ax=ax, shrink=0.6, pad=0.1, label=field)

    ax.set_title(title or f"{field} on icosahedral grid\n({data.n} points)",
                 fontsize=11)
    _style_sphere_axes(ax)
    return fig, ax


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

def _style_sphere_axes(ax):
    ax.set_xlabel("x"); ax.set_ylabel("y"); ax.set_zlabel("z")
    lim = 1.1
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_zlim(-lim, lim)
    ax.set_box_aspect((1, 1, 1))
    ax.tick_params(labelsize=7)
