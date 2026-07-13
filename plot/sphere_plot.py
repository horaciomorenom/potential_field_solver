"""Sphere visualisation functions for potential-field-solver output."""
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401 (registers 3d projection)
from matplotlib.ticker import FixedLocator, NullLocator

try:
    from .loader import GridData
    from .style import WIDTH_1COL, WIDTH_2COL
except ImportError:
    from loader import GridData
    from style import WIDTH_1COL, WIDTH_2COL


# Math symbols used for colorbar labels, keyed by CSV field name.
_FIELD_SYMBOLS = {
    "potential":  r"$\Psi$",
    "grad_r":     r"$B_r$",
    "grad_theta": r"$B_\theta$",
    "grad_phi":   r"$B_\phi$",
}

# Longer descriptive labels used for plot titles (fall back to the symbol).
_FIELD_TITLES = {
    "potential": r"magnetic potential $\Psi$",
}

# Fields that are signed (can be positive or negative) and should therefore
# be plotted with a colour scale centred on zero. 'area' is always
# non-negative and is excluded.
_SIGNED_FIELDS = {"potential", "grad_r", "grad_theta", "grad_phi"}


def _title_label(field: str) -> str:
    """Descriptive title label for a field, defaulting to its math symbol."""
    return _FIELD_TITLES.get(field, _FIELD_SYMBOLS.get(field, field))


def _symmetric_vlim(field: str, values):
    """
    Return (vmin, vmax) symmetric about zero for signed fields, so 0 sits
    at the centre of a diverging colormap. Returns (None, None) for fields
    that aren't signed (e.g. 'area'), leaving matplotlib's default scaling.
    """
    if field not in _SIGNED_FIELDS:
        return None, None
    vmax = float(np.max(np.abs(values))) or 1.0
    return -vmax, vmax


def _grid_suffix(grid: str | None) -> str:
    """' on <grid> grid' for a title, or '' when no grid type was given."""
    return f" on {grid} grid" if grid else ""


def _bc_prefix(bc: str | None) -> str:
    """'<bc> ' for a title, or '' when no boundary-condition type was given."""
    return f"{bc} " if bc else ""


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


def _make_ax(ax, figsize=(WIDTH_1COL, WIDTH_1COL * 0.92)):
    """Return an existing Axes3D or create one."""
    if ax is not None:
        return ax.get_figure(), ax
    fig = plt.figure(figsize=figsize)
    return fig, fig.add_subplot(111, projection="3d")


def _make_ax_2d(ax, figsize=(WIDTH_2COL, WIDTH_2COL * 0.5), projection=None):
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
                 title: str | None = None,
                 ax=None,
                 exact: bool = False,
                 grid: str | None = None):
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

    if title is None:
        prefix = "Exact " if exact else ""
        title = f"{prefix}{grid} grid" if grid else f"{prefix}Grid"
    count = "" if exact else f"\n({data.n} points)"
    ax.set_title(f"{title}{count}")
    _style_sphere_axes(ax)
    return fig, ax


def plot_field_3d(data: GridData,
                  field: str = "area",
                  cmap: str = "viridis",
                  point_size: float = 12.0,
                  wireframe: bool = True,
                  title: str | None = None,
                  ax=None,
                  exact: bool = False,
                  grid: str | None = None,
                  bc: str | None = None):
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
    vmin, vmax = _symmetric_vlim(field, values)
    sc = ax.scatter(data.x, data.y, data.z, s=point_size, c=values,
                    cmap=cmap, vmin=vmin, vmax=vmax, depthshade=True)
    fig.colorbar(sc, ax=ax, shrink=0.6, pad=0.1,
                 label=_FIELD_SYMBOLS.get(field, field))

    label = _title_label(field)
    prefix = "Exact " if exact else ""
    count = "" if exact else f"\n({data.n} points)"
    ax.set_title(title or f"{prefix}{_bc_prefix(bc)}{label}{_grid_suffix(grid)}{count}")
    _style_sphere_axes(ax)
    return fig, ax


def plot_field_2d(data: GridData,
                  field: str = "potential",
                  cmap: str = "RdBu_r",
                  levels: int = 20,
                  title: str | None = None,
                  projection: str = "latlon",
                  ax=None,
                  exact: bool = False,
                  grid: str | None = None,
                  bc: str | None = None):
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
    vmin, vmax = _symmetric_vlim(field, data.field(field))
    tri, values = _build_ll_triangulation(lon, lat, data.field(field))

    if projected:
        lon_g, lat_g, z_g = _interp_to_regular_grid(tri, values)
        tc = ax.pcolormesh(lon_g, lat_g, z_g, cmap=cmap, shading="gouraud",
                           vmin=vmin, vmax=vmax)
        ax.grid(True)
    else:
        tc = ax.tricontourf(tri, values, levels=levels, cmap=cmap,
                            vmin=vmin, vmax=vmax)
        ax.set_xlim(-180, 180)
        ax.set_ylim(-90, 90)
        ax.set_xticks(range(-180, 181, 60))
        ax.set_yticks(range(-90, 91, 30))
        ax.set_xlabel("longitude (°)")
        ax.set_ylabel("latitude (°)")
        ax.grid(linewidth=0.4, color="gray", alpha=0.5)

    fig.colorbar(tc, ax=ax, label=_FIELD_SYMBOLS.get(field, field),
                 shrink=0.8, pad=0.02)

    label = _title_label(field)
    prefix = "Exact " if exact else ""
    count = "" if exact else f"\n({data.n} points)"
    ax.set_title(title or f"{prefix}{_bc_prefix(bc)}{label}{_grid_suffix(grid)}{count}")
    return fig, ax


# ---------------------------------------------------------------------------
# Tangential magnetic-field panels (B_theta and B_phi side by side)
# ---------------------------------------------------------------------------

# B = -grad(psi); grad_theta / grad_phi are the tangential field components.
_TANGENTIAL_FIELDS = (
    ("grad_theta", r"$B_\theta$"),
    ("grad_phi",   r"$B_\phi$"),
)


def plot_tangential_2d(data: GridData,
                       cmap: str = "RdBu_r",
                       levels: int = 20,
                       projection: str = "latlon",
                       title: str | None = None,
                       symmetric: bool = True,
                       exact: bool = False,
                       grid: str | None = None,
                       bc: str | None = None):
    """
    Two-panel lat/lon map of the tangential magnetic-field components
    ``grad_theta`` (B_theta) and ``grad_phi`` (B_phi) side by side.

    Parameters
    ----------
    data       : GridData from loader.load_grid()
    cmap       : matplotlib colormap (diverging recommended)
    levels     : number of contour levels (latlon projection only)
    projection : "latlon" (equirectangular), "mollweide", or "hammer"
    title      : overall figure title
    symmetric  : centre each panel's colour scale on zero (handled per panel)

    Returns
    -------
    fig, (ax_theta, ax_phi)
    """
    projected = projection in ("mollweide", "hammer")
    subplot_kw = {"projection": projection} if projected else {}
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH_2COL, WIDTH_2COL * 0.36),
                             subplot_kw=subplot_kw)

    for ax, (field, label) in zip(axes, _TANGENTIAL_FIELDS):
        plot_field_2d(data, field=field, cmap=cmap, levels=levels,
                      projection=projection, title=label, ax=ax)

    name = "Exact tangential magnetic field" if exact else "Tangential magnetic field"
    count = "" if exact else f"  ({data.n} points)"
    fig.suptitle(title or f"{_bc_prefix(bc)}{name}{_grid_suffix(grid)}{count}")
    fig.tight_layout()
    return fig, tuple(axes)


def plot_tangential_3d(data: GridData,
                       cmap: str = "RdBu_r",
                       point_size: float = 12.0,
                       wireframe: bool = True,
                       title: str | None = None,
                       exact: bool = False,
                       grid: str | None = None,
                       bc: str | None = None):
    """
    Two-panel 3D sphere scatter of the tangential magnetic-field components
    ``grad_theta`` (B_theta) and ``grad_phi`` (B_phi) side by side.

    Returns
    -------
    fig, (ax_theta, ax_phi)
    """
    fig = plt.figure(figsize=(WIDTH_2COL, WIDTH_2COL * 0.5))
    axes = []
    for i, (field, label) in enumerate(_TANGENTIAL_FIELDS):
        ax = fig.add_subplot(1, 2, i + 1, projection="3d")
        plot_field_3d(data, field=field, cmap=cmap, point_size=point_size,
                      wireframe=wireframe, title=label, ax=ax)
        axes.append(ax)

    name = "Exact tangential magnetic field" if exact else "Tangential magnetic field"
    count = "" if exact else f"  ({data.n} points)"
    fig.suptitle(title or f"{_bc_prefix(bc)}{name}{_grid_suffix(grid)}{count}")
    return fig, tuple(axes)


# ---------------------------------------------------------------------------
# Full-field quiver (radial background + tangential arrows)
# ---------------------------------------------------------------------------

def plot_field_quiver_2d(data: GridData,
                         cmap: str = "RdBu_r",
                         levels: int = 20,
                         projection: str = "latlon",
                         density: int = 24,
                         scale: float | None = None,
                         title: str | None = None,
                         ax=None,
                         exact: bool = False,
                         grid: str | None = None,
                         bc: str | None = None):
    """
    Quiver map of the full magnetic field using all three components.

    The radial component ``grad_r`` (B_r) is drawn as a filled-contour
    background, and the tangential components are overlaid as arrows:
    eastward = ``grad_phi`` (B_phi), northward = ``-grad_theta`` (B_theta,
    negated because theta is a co-latitude that increases southward).

    Arrows are interpolated onto a coarse regular ``density × density//2``
    lon/lat lattice so the field stays legible on dense grids.

    Parameters
    ----------
    data       : GridData from loader.load_grid()
    cmap       : colormap for the radial background (diverging recommended)
    levels     : number of contour levels (latlon projection only)
    projection : "latlon" (equirectangular), "mollweide", or "hammer"
    density    : number of arrows along longitude (latitude gets density//2)
    scale      : matplotlib quiver scale (None = autoscale)
    title      : axes title
    ax         : existing 2D Axes to draw into

    Returns
    -------
    fig, ax
    """
    if not np.any(data.z != 0):
        raise ValueError("quiver requires a spherical grid (z != 0).")

    projected = projection in ("mollweide", "hammer")
    fig, ax = _make_ax_2d(ax, projection=projection if projected else None)

    lon = np.degrees(np.arctan2(data.y, data.x))            # [-180, 180]
    lat = np.degrees(np.arcsin(np.clip(data.z, -1.0, 1.0))) # [ -90,  90]

    # --- radial component as background ---------------------------------
    tri_r, br = _build_ll_triangulation(lon, lat, data.grad_r)
    vmax = np.max(np.abs(data.grad_r))
    if vmax == 0:
        vmax = 1.0

    if projected:
        lon_g, lat_g, br_g = _interp_to_regular_grid(tri_r, br)
        bg = ax.pcolormesh(lon_g, lat_g, br_g, cmap=cmap, shading="gouraud",
                           vmin=-vmax, vmax=vmax)
        ax.grid(True)
    else:
        bg = ax.tricontourf(tri_r, br, levels=levels, cmap=cmap,
                            vmin=-vmax, vmax=vmax)
        ax.set_xlim(-180, 180)
        ax.set_ylim(-90, 90)
        ax.set_xticks(range(-180, 181, 60))
        ax.set_yticks(range(-90, 91, 30))
        ax.set_xlabel("longitude (°)")
        ax.set_ylabel("latitude (°)")
        ax.grid(linewidth=0.4, color="gray", alpha=0.5)

    fig.colorbar(bg, ax=ax, label=r"$B_r$ (grad_r)", shrink=0.8, pad=0.02)

    # --- tangential components as arrows ---------------------------------
    tri_u, u_aug = _build_ll_triangulation(lon, lat,  data.grad_phi)    # east
    tri_v, v_aug = _build_ll_triangulation(lon, lat, -data.grad_theta)  # north

    nlon_q = max(2, density)
    nlat_q = max(2, density // 2)
    qlon = np.linspace(-180, 180, nlon_q + 2)[1:-1]   # drop antimeridian edges
    qlat = np.linspace(-90, 90, nlat_q + 2)[1:-1]     # drop the poles
    QLON, QLAT = np.meshgrid(qlon, qlat)

    U = mtri.LinearTriInterpolator(tri_u, u_aug)(QLON, QLAT)
    V = mtri.LinearTriInterpolator(tri_v, v_aug)(QLON, QLAT)

    px = np.deg2rad(QLON) if projected else QLON
    py = np.deg2rad(QLAT) if projected else QLAT
    ax.quiver(px, py, U, V, color="black", scale=scale,
              width=0.0025, pivot="mid")

    name = "Exact magnetic field quiver" if exact else "Magnetic field quiver"
    count = "" if exact else f"  ({data.n} points)"
    ax.set_title(
        title or (f"{_bc_prefix(bc)}{name}{_grid_suffix(grid)}\n"
                  f"colour $B_r$, arrows $(B_\\phi, B_\\theta)${count}")
    )
    return fig, ax


def _subsample_indices(lon, lat, nlon, nlat):
    """Return one representative point index per coarse lon/lat bin."""
    blon = np.clip(((lon + 180.0) / 360.0 * nlon).astype(int), 0, nlon - 1)
    blat = np.clip(((lat +  90.0) / 180.0 * nlat).astype(int), 0, nlat - 1)
    _, idx = np.unique(blat * nlon + blon, return_index=True)
    return idx


def plot_field_quiver_3d(data: GridData,
                         cmap: str = "viridis",
                         density: int = 24,
                         length: float = 0.18,
                         wireframe: bool = True,
                         title: str | None = None,
                         ax=None,
                         exact: bool = False,
                         grid: str | None = None,
                         bc: str | None = None):
    """
    3D quiver of the full magnetic field on the sphere.

    At every (subsampled) grid point the spherical components
    ``(grad_r, grad_theta, grad_phi)`` = ``(B_r, B_theta, B_phi)`` are
    converted to a Cartesian vector and drawn as an arrow.  Arrows are
    drawn at unit length and coloured by the field magnitude
    ``|B| = sqrt(B_r^2 + B_theta^2 + B_phi^2)``.

    Parameters
    ----------
    data      : GridData from loader.load_grid()
    cmap      : colormap for arrow magnitude
    density   : number of bins along longitude (latitude gets density//2)
    length    : arrow length (sphere has radius 1)
    wireframe : overlay a translucent reference sphere
    title     : axes title
    ax        : existing Axes3D

    Returns
    -------
    fig, ax
    """
    if not np.any(data.z != 0):
        raise ValueError("quiver requires a spherical grid (z != 0).")

    fig, ax = _make_ax(ax)
    if wireframe:
        plot_sphere_wireframe(ax)

    lon = np.degrees(np.arctan2(data.y, data.x))
    lat = np.degrees(np.arcsin(np.clip(data.z, -1.0, 1.0)))
    sel = _subsample_indices(lon, lat, max(2, density), max(2, density // 2))

    x, y, z = data.x[sel], data.y[sel], data.z[sel]
    br, bth, bph = data.grad_r[sel], data.grad_theta[sel], data.grad_phi[sel]

    # Spherical -> Cartesian using the local (r_hat, theta_hat, phi_hat) basis.
    cos_t = np.clip(z, -1.0, 1.0)                 # z = cos(theta)
    sin_t = np.sqrt(np.maximum(1.0 - cos_t**2, 0.0))
    phi   = np.arctan2(y, x)
    cos_p, sin_p = np.cos(phi), np.sin(phi)

    vx = br * sin_t * cos_p + bth * cos_t * cos_p - bph * sin_p
    vy = br * sin_t * sin_p + bth * cos_t * sin_p + bph * cos_p
    vz = br * cos_t          - bth * sin_t

    mag = np.sqrt(br**2 + bth**2 + bph**2)

    # Colour arrows by magnitude.  3D quiver draws each arrow as 3 segments
    # (shaft + 2 head lines), so the colour array must be tiled accordingly.
    norm = (mag - mag.min()) / (np.ptp(mag) or 1.0)
    colors = plt.get_cmap(cmap)(np.concatenate([norm, np.repeat(norm, 2)]))

    ax.quiver(x, y, z, vx, vy, vz,
              length=length, normalize=True, colors=colors, linewidth=0.7)

    sm = plt.cm.ScalarMappable(cmap=cmap,
                               norm=plt.Normalize(mag.min(), mag.max()))
    fig.colorbar(sm, ax=ax, shrink=0.6, pad=0.1, label=r"$|B|$")

    name = "Exact magnetic field quiver" if exact else "Magnetic field quiver"
    count = "" if exact else f"  ({len(sel)} arrows / {data.n} points)"
    ax.set_title(title or f"{_bc_prefix(bc)}{name}{_grid_suffix(grid)}{count}")
    _style_sphere_axes(ax)
    return fig, ax


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

def _style_sphere_axes(ax):
    ax.set_xlabel("x", fontsize=7, labelpad=-6)
    ax.set_ylabel("y", fontsize=7, labelpad=-6)
    ax.set_zlabel("z", fontsize=7, labelpad=-6)
    lim = 1.1
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_zlim(-lim, lim)
    ax.set_box_aspect((1, 1, 1))
    for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
        axis.set_major_locator(FixedLocator([-1, -0.5, 0, 0.5, 1]))
        axis.set_minor_locator(NullLocator())
    ax.tick_params(labelsize=6, which="both", pad=-2)
    ax.title.set_fontsize(9)
