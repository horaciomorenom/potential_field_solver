"""Deviation analysis between exact and computed potential fields."""
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.tri as mtri

try:
    from .loader import GridData
except ImportError:
    from loader import GridData

try:
    from .sphere_plot import plot_sphere_wireframe, _style_sphere_axes, _make_ax, _make_ax_2d
except ImportError:
    from sphere_plot import plot_sphere_wireframe, _style_sphere_axes, _make_ax, _make_ax_2d


# ---------------------------------------------------------------------------
# Deviation computation
# ---------------------------------------------------------------------------

def compute_deviation(exact: GridData, computed: GridData) -> np.ndarray:
    """Return point-wise deviation: computed.potential - exact.potential."""
    if exact.n != computed.n:
        raise ValueError(
            f"Grid size mismatch: exact has {exact.n} points, "
            f"computed has {computed.n} points."
        )
    return computed.potential - exact.potential


def deviation_stats(deviation: np.ndarray, areas: np.ndarray) -> dict:
    """
    Compute error norms.

    Returns a dict with:
      l_inf   : max |deviation|
      l2      : sqrt( sum(deviation^2 * area) / sum(area) )
      mean    : area-weighted mean deviation
    """
    w       = areas / areas.sum()
    l_inf   = np.max(np.abs(deviation))
    l2      = np.sqrt(np.sum(deviation**2 * w))
    mean    = np.sum(deviation * w)
    return {"l_inf": l_inf, "l2": l2, "mean": mean}


# ---------------------------------------------------------------------------
# Plot functions
# ---------------------------------------------------------------------------

def plot_deviation_3d(exact: GridData, computed: GridData,
                      cmap: str = "RdBu_r",
                      point_size: float = 12.0,
                      wireframe: bool = True,
                      title: str | None = None,
                      ax=None):
    """
    Scatter-plot the sphere coloured by (computed - exact) potential.

    Returns
    -------
    fig, ax, deviation array
    """
    dev = compute_deviation(exact, computed)
    fig, ax = _make_ax(ax)

    if wireframe:
        plot_sphere_wireframe(ax)

    vmax = np.max(np.abs(dev))
    sc = ax.scatter(exact.x, exact.y, exact.z,
                    s=point_size, c=dev,
                    cmap=cmap, vmin=-vmax, vmax=vmax, depthshade=True)
    fig.colorbar(sc, ax=ax, shrink=0.6, pad=0.1,
                 label=r"$\Psi_\mathrm{computed} - \Psi_\mathrm{exact}$")

    stats = deviation_stats(dev, exact.area)
    ax.set_title(
        title or (
            f"Potential deviation  ({exact.n} pts)\n"
            f"$L_\\infty$={stats['l_inf']:.2e}   "
            f"$L_2$={stats['l2']:.2e}"
        ),
        fontsize=10,
    )
    _style_sphere_axes(ax)
    return fig, ax, dev


def plot_deviation_2d(exact: GridData, computed: GridData,
                      cmap: str = "RdBu_r",
                      levels: int = 20,
                      title: str | None = None,
                      ax=None):
    """
    Filled-contour lat/lon map of (computed - exact) potential.

    Returns
    -------
    fig, ax, deviation array
    """
    if not np.any(exact.z != 0):
        raise ValueError("--view 2d requires a spherical grid (z != 0).")

    dev = compute_deviation(exact, computed)
    fig, ax = _make_ax_2d(ax)

    lon = np.degrees(np.arctan2(exact.y, exact.x))
    lat = np.degrees(np.arcsin(np.clip(exact.z, -1.0, 1.0)))

    tri = mtri.Triangulation(lon, lat)
    lon_verts = lon[tri.triangles]
    tri.set_mask(np.max(lon_verts, axis=1) - np.min(lon_verts, axis=1) > 180)

    vmax = np.max(np.abs(dev))
    tc = ax.tricontourf(tri, dev, levels=levels,
                        cmap=cmap, vmin=-vmax, vmax=vmax)
    fig.colorbar(tc, ax=ax, shrink=0.8, pad=0.02,
                 label=r"$\Psi_\mathrm{computed} - \Psi_\mathrm{exact}$")

    ax.set_xlim(-180, 180)
    ax.set_ylim(-90, 90)
    ax.set_xticks(range(-180, 181, 60))
    ax.set_yticks(range(-90, 91, 30))
    ax.set_xlabel("longitude (°)")
    ax.set_ylabel("latitude (°)")
    ax.grid(linewidth=0.4, color="gray", alpha=0.5)

    stats = deviation_stats(dev, exact.area)
    ax.set_title(
        title or (
            f"Potential deviation — lat/lon  ({exact.n} pts)\n"
            f"$L_\\infty$={stats['l_inf']:.2e}   "
            f"$L_2$={stats['l2']:.2e}"
        ),
        fontsize=10,
    )
    return fig, ax, dev
