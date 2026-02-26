"""Sphere visualisation functions for potential-field-solver output."""
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401 (registers 3d projection)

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


def _make_ax_2d(ax, figsize=(10, 5)):
    """Return an existing 2D Axes or create one."""
    if ax is not None:
        return ax.get_figure(), ax
    fig, ax = plt.subplots(figsize=figsize)
    return fig, ax


def plot_sphere_wireframe(ax, radius: float = 1.0, resolution: int = 20,
                          color: str = "lightgray", alpha: float = 0.15):
    """Draw a transparent wireframe reference sphere."""
    u = np.linspace(0, 2 * np.pi, resolution)
    v = np.linspace(0, np.pi, resolution)
    xs = radius * np.outer(np.cos(u), np.sin(v))
    ys = radius * np.outer(np.sin(u), np.sin(v))
    zs = radius * np.outer(np.ones_like(u), np.cos(v))
    ax.plot_wireframe(xs, ys, zs, color=color, alpha=alpha, linewidth=0.4)


def plot_sphere_surface(ax, radius: float = 1.0, resolution: int = 50,
                        color: str = "white", alpha: float = 0.35):
    """Draw a semi-transparent sphere surface as a depth cue."""
    u = np.linspace(0, 2 * np.pi, resolution)
    v = np.linspace(0, np.pi, resolution)
    xs = radius * np.outer(np.cos(u), np.sin(v))
    ys = radius * np.outer(np.sin(u), np.sin(v))
    zs = radius * np.outer(np.ones_like(u), np.cos(v))
    ax.plot_surface(xs, ys, zs, color=color, alpha=alpha,
                    linewidth=0, antialiased=True, shade=True)


def _front_mask(x, y, z, ax) -> np.ndarray:
    """Boolean mask that is True for points on the hemisphere facing the camera.

    Matplotlib 3D cannot depth-sort a surface against scatter points, so we
    cull back-facing points instead of relying on occlusion.
    """
    elev = np.radians(ax.elev if ax.elev is not None else 30)
    azim = np.radians(ax.azim if ax.azim is not None else -60)
    vx = np.cos(elev) * np.cos(azim)
    vy = np.cos(elev) * np.sin(azim)
    vz = np.sin(elev)
    dot = np.asarray(x) * vx + np.asarray(y) * vy + np.asarray(z) * vz
    return dot >= 0


# ---------------------------------------------------------------------------
# Main plot functions
# ---------------------------------------------------------------------------

def plot_grid_3d(data: GridData,
                 color: str = "steelblue",
                 point_size: float = 8.0,
                 surface: bool = True,
                 title: str = "Icosahedral grid",
                 ax=None):
    """
    Scatter-plot the grid points on the sphere.

    Parameters
    ----------
    data        : GridData from loader.load_grid()
    color       : uniform marker colour
    point_size  : marker size
    surface     : draw a semi-transparent sphere surface to occlude back-side points
    title       : axes title
    ax          : existing Axes3D to draw into (creates one if None)

    Returns
    -------
    fig, ax
    """
    fig, ax = _make_ax(ax)

    if surface:
        plot_sphere_surface(ax)
        mask = _front_mask(data.x, data.y, data.z, ax)
        x, y, z = data.x[mask], data.y[mask], data.z[mask]
    else:
        x, y, z = data.x, data.y, data.z

    ax.scatter(x, y, z, s=point_size, c=color, depthshade=True)

    ax.set_title(f"{title}\n({data.n} points)", fontsize=11)
    _style_sphere_axes(ax)
    return fig, ax


def plot_field_3d(data: GridData,
                  field: str = "area",
                  cmap: str = "viridis",
                  point_size: float = 12.0,
                  surface: bool = True,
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
    surface     : draw a semi-transparent sphere surface to occlude back-side points
    title       : axes title (defaults to field name)
    ax          : existing Axes3D

    Returns
    -------
    fig, ax
    """
    fig, ax = _make_ax(ax)

    if surface:
        plot_sphere_surface(ax)
        mask = _front_mask(data.x, data.y, data.z, ax)
        x, y, z = data.x[mask], data.y[mask], data.z[mask]
        values = data.field(field)[mask]
    else:
        x, y, z = data.x, data.y, data.z
        values = data.field(field)

    sc = ax.scatter(x, y, z, s=point_size, c=values, cmap=cmap, depthshade=True)
    fig.colorbar(sc, ax=ax, shrink=0.6, pad=0.1, label=field)

    ax.set_title(title or f"{field} on icosahedral grid\n({data.n} points)",
                 fontsize=11)
    _style_sphere_axes(ax)
    return fig, ax


def plot_field_2d(data: GridData,
                  field: str = "potential",
                  cmap: str = "RdBu_r",
                  levels: int = 20,
                  title: str | None = None,
                  ax=None):
    """
    Plot a scalar field on the sphere as a filled-contour lat/lon map.

    Converts (x, y, z) → (lon, lat), builds a Delaunay triangulation, and
    masks any triangle that spans more than 180° in longitude to suppress
    antimeridian seam artefacts.

    Parameters
    ----------
    data   : GridData from loader.load_grid()
    field  : field name to plot ('potential', 'area', 'grad_x', …)
    cmap   : matplotlib colormap
    levels : number of contour levels
    title  : axes title (defaults to field name)
    ax     : existing 2D Axes to draw into (creates one if None)

    Returns
    -------
    fig, ax
    """
    if not np.any(data.z != 0):
        raise ValueError(
            "--view 2d requires a spherical grid (z != 0). "
            "Use 'icos_grid' in your namelist instead of 'grid'."
        )

    fig, ax = _make_ax_2d(ax)

    lon = np.degrees(np.arctan2(data.y, data.x))           # [-180, 180]
    lat = np.degrees(np.arcsin(np.clip(data.z, -1.0, 1.0))) # [ -90,  90]

    # Build triangulation then mask triangles that straddle the antimeridian
    tri = mtri.Triangulation(lon, lat)
    lon_verts = lon[tri.triangles]                           # (n_tri, 3)
    seam = np.max(lon_verts, axis=1) - np.min(lon_verts, axis=1) > 180
    tri.set_mask(seam)

    tc = ax.tricontourf(tri, data.field(field), levels=levels, cmap=cmap)
    fig.colorbar(tc, ax=ax, label=field, shrink=0.8, pad=0.02)

    ax.set_xlim(-180, 180)
    ax.set_ylim(-90, 90)
    ax.set_xticks(range(-180, 181, 60))
    ax.set_yticks(range(-90, 91, 30))
    ax.set_xlabel("longitude (°)")
    ax.set_ylabel("latitude (°)")
    ax.grid(linewidth=0.4, color="gray", alpha=0.5)
    ax.set_title(title or f"{field} — lat/lon projection\n({data.n} points)",
                 fontsize=11)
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
