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

def _build_ll_triangulation(lon, lat, values):
    """
    Build a lat/lon Delaunay triangulation for use with tricontourf,
    with two corrections applied:

    1. Polar extension — synthetic points are added at lat = ±90° spanning
       all longitudes.  This prevents white gaps at the poles and at the
       four corners of the rectangular map window.  Each pole's value is
       taken from the data point nearest to that pole.

    2. Per-edge seam masking — a triangle is masked only when one of its
       *edges* spans more than 180° in longitude, which correctly identifies
       antimeridian-crossing triangles without accidentally removing
       wide-longitude triangles that legitimately cover the polar caps.

    Parameters
    ----------
    lon, lat : arrays in degrees
    values   : scalar field values

    Returns
    -------
    tri        : mtri.Triangulation (with mask applied)
    val_aug    : values array extended with the synthetic pole values
    """
    pole_lons = np.arange(-180, 181, 10.0)
    n_val = values[np.argmax(lat)]
    s_val = values[np.argmin(lat)]

    lon_aug = np.concatenate([lon, pole_lons, pole_lons])
    lat_aug = np.concatenate([lat,
                               np.full(len(pole_lons),  90.0),
                               np.full(len(pole_lons), -90.0)])
    val_aug = np.concatenate([values,
                               np.full(len(pole_lons), n_val),
                               np.full(len(pole_lons), s_val)])

    tri = mtri.Triangulation(lon_aug, lat_aug)

    # Mask only triangles where an edge crosses the antimeridian
    lv  = lon_aug[tri.triangles]          # (n_tri, 3)
    a, b, c = lv[:, 0], lv[:, 1], lv[:, 2]
    seam = (np.abs(a - b) > 180) | (np.abs(b - c) > 180) | (np.abs(a - c) > 180)
    tri.set_mask(seam)

    return tri, val_aug


def _interp_to_regular_grid(tri, values, nlon=361, nlat=181):
    """
    Interpolate a triangulated scalar field onto a regular lon/lat grid.

    Uses the *degree-space* triangulation built by `_build_ll_triangulation`
    and returns radian-valued meshgrids suitable for projected axes.

    Parameters
    ----------
    tri    : mtri.Triangulation  (in degrees, with seam mask)
    values : 1-D values array matching *tri*
    nlon   : number of longitude samples
    nlat   : number of latitude samples

    Returns
    -------
    lon_grid, lat_grid : 2-D arrays in **radians**
    z_grid             : 2-D interpolated values (NaN outside convex hull)
    """
    lon1d = np.linspace(-180, 180, nlon)
    lat1d = np.linspace(-90, 90, nlat)
    lon_grid_deg, lat_grid_deg = np.meshgrid(lon1d, lat1d)

    interp = mtri.LinearTriInterpolator(tri, values)
    z_grid = interp(lon_grid_deg, lat_grid_deg)

    lon_grid_rad = np.deg2rad(lon_grid_deg)
    lat_grid_rad = np.deg2rad(lat_grid_deg)
    return lon_grid_rad, lat_grid_rad, z_grid


def _make_ax(ax, figsize=(8, 7)):
    """Return an existing Axes3D or create one."""
    if ax is not None:
        return ax.get_figure(), ax
    fig = plt.figure(figsize=figsize)
    return fig, fig.add_subplot(111, projection="3d")


def _make_ax_2d(ax, figsize=(10, 5), projection=None):
    """Return an existing 2D Axes or create one.

    Parameters
    ----------
    projection : None, "mollweide", or "hammer"
        When set, the axes use the corresponding matplotlib projection.
    """
    if ax is not None:
        return ax.get_figure(), ax
    if projection in ("mollweide", "hammer"):
        fig = plt.figure(figsize=figsize)
        ax = fig.add_subplot(111, projection=projection)
        return fig, ax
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
    wireframe   : overlay a translucent wireframe reference sphere
    title       : axes title
    ax          : existing Axes3D to draw into (creates one if None)

    Returns
    -------
    fig, ax
    """
    fig, ax = _make_ax(ax)

    if wireframe:
        plot_sphere_wireframe(ax)

    ax.scatter(data.x, data.y, data.z, s=point_size, c=color, depthshade=True)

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
    field       : field name to colour by ('area', 'potential', 'grad_r', …)
    cmap        : matplotlib colormap name
    point_size  : marker size
    wireframe   : overlay a translucent wireframe reference sphere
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
    sc = ax.scatter(data.x, data.y, data.z, s=point_size, c=values,
                    cmap=cmap, depthshade=True)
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
                  projection: str = "latlon",
                  ax=None):
    """
    Plot a scalar field on the sphere as a filled-contour lat/lon map.

    Converts (x, y, z) → (lon, lat), builds a Delaunay triangulation, and
    masks any triangle that spans more than 180° in longitude to suppress
    antimeridian seam artefacts.

    Parameters
    ----------
    data       : GridData from loader.load_grid()
    field      : field name to plot ('potential', 'area', 'grad_r', …)
    cmap       : matplotlib colormap
    levels     : number of contour levels
    title      : axes title (defaults to field name)
    projection : "latlon" (equirectangular), "mollweide", or "hammer"
    ax         : existing 2D Axes to draw into (creates one if None)

    Returns
    -------
    fig, ax
    """
    if not np.any(data.z != 0):
        raise ValueError(
            "--view 2d requires a spherical grid (z != 0). "
            "Use 'icos_grid' in your namelist instead of 'grid'."
        )

    projected = projection in ("mollweide", "hammer")
    fig, ax = _make_ax_2d(ax, projection=projection if projected else None)

    lon = np.degrees(np.arctan2(data.y, data.x))            # [-180, 180]
    lat = np.degrees(np.arcsin(np.clip(data.z, -1.0, 1.0))) # [ -90,  90]
    tri, values = _build_ll_triangulation(lon, lat, data.field(field))

    if projected:
        lon_g, lat_g, z_g = _interp_to_regular_grid(tri, values)
        tc = ax.pcolormesh(lon_g, lat_g, z_g, cmap=cmap, shading="gouraud")
        ax.grid(True)
    else:
        tc = ax.tricontourf(tri, values, levels=levels, cmap=cmap)
        ax.set_xlim(-180, 180)
        ax.set_ylim(-90, 90)
        ax.set_xticks(range(-180, 181, 60))
        ax.set_yticks(range(-90, 91, 30))
        ax.set_xlabel("longitude (°)")
        ax.set_ylabel("latitude (°)")
        ax.grid(linewidth=0.4, color="gray", alpha=0.5)

    fig.colorbar(tc, ax=ax, label=field, shrink=0.8, pad=0.02)

    proj_label = projection if projected else "lat/lon"
    ax.set_title(title or f"{field} — {proj_label} projection\n({data.n} points)",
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
