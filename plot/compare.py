"""Deviation analysis between exact and computed potential fields."""
import glob
import os
import re
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.tri as mtri

try:
    from .loader import GridData, load_grid
    from .style import WIDTH_1COL
except ImportError:
    from loader import GridData, load_grid
    from style import WIDTH_1COL

try:
    from .sphere_plot import (plot_sphere_wireframe, _style_sphere_axes,
                               _make_ax, _make_ax_2d,
                               _build_ll_triangulation,
                               _interp_to_regular_grid)
except ImportError:
    from sphere_plot import (plot_sphere_wireframe, _style_sphere_axes,
                              _make_ax, _make_ax_2d,
                              _build_ll_triangulation,
                              _interp_to_regular_grid)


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
    if vmax == 0:          # identical fields: avoid vmin == vmax
        vmax = 1.0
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
    )
    _style_sphere_axes(ax)
    return fig, ax, dev


def plot_deviation_2d(exact: GridData, computed: GridData,
                      cmap: str = "RdBu_r",
                      levels: int = 20,
                      title: str | None = None,
                      projection: str = "latlon",
                      ax=None):
    """
    Filled-contour lat/lon map of (computed - exact) potential.

    Parameters
    ----------
    projection : "latlon" (equirectangular), "mollweide", or "hammer"

    Returns
    -------
    fig, ax, deviation array
    """
    if not np.any(exact.z != 0):
        raise ValueError("--view 2d requires a spherical grid (z != 0).")

    dev = compute_deviation(exact, computed)
    projected = projection in ("mollweide", "hammer")
    fig, ax = _make_ax_2d(ax, projection=projection if projected else None)

    lon = np.degrees(np.arctan2(exact.y, exact.x))
    lat = np.degrees(np.arcsin(np.clip(exact.z, -1.0, 1.0)))
    tri, dev_aug = _build_ll_triangulation(lon, lat, dev)

    vmax = np.max(np.abs(dev))
    if vmax == 0:          # identical fields: avoid vmin == vmax
        vmax = 1.0
    if projected:
        lon_g, lat_g, z_g = _interp_to_regular_grid(tri, dev_aug)
        tc = ax.pcolormesh(lon_g, lat_g, z_g, cmap=cmap, shading="gouraud",
                           vmin=-vmax, vmax=vmax)
        ax.grid(True)
    else:
        tc = ax.tricontourf(tri, dev_aug, levels=levels,
                            cmap=cmap, vmin=-vmax, vmax=vmax)
        ax.set_xlim(-180, 180)
        ax.set_ylim(-90, 90)
        ax.set_xticks(range(-180, 181, 60))
        ax.set_yticks(range(-90, 91, 30))
        ax.set_xlabel("longitude (°)")
        ax.set_ylabel("latitude (°)")
        ax.grid(linewidth=0.4, color="gray", alpha=0.5)

    fig.colorbar(tc, ax=ax, shrink=0.8, pad=0.02,
                 label=r"$\Psi_\mathrm{computed} - \Psi_\mathrm{exact}$")

    stats = deviation_stats(dev, exact.area)
    proj_label = projection if projected else "lat/lon"
    ax.set_title(
        title or (
            f"Potential deviation — {proj_label}  ({exact.n} pts)\n"
            f"$L_\\infty$={stats['l_inf']:.2e}   "
            f"$L_2$={stats['l2']:.2e}"
        ),
    )
    return fig, ax, dev


# ---------------------------------------------------------------------------
# Convergence analysis across grid levels
# ---------------------------------------------------------------------------

def convergence_data(data_dir: str) -> list[dict]:
    """
    Scan *data_dir* for pairs of ``reconstruction_<tag>.csv`` /
    ``exact_<tag>.csv``, compute error norms for each pair, and return
    a list of result dicts sorted by ascending point count.

    Each dict contains:
      tag    : the label extracted from the filename (e.g. "3", "4", "5")
      n      : number of grid points
      l_inf  : max |reconstruction - exact|
      l2     : area-weighted L2 norm of the deviation
      mean   : area-weighted mean deviation
    """
    pattern = os.path.join(data_dir, "reconstruction_*.csv")
    recon_files = sorted(glob.glob(pattern))
    if not recon_files:
        raise FileNotFoundError(
            f"No reconstruction_*.csv files found in '{data_dir}'"
        )

    results = []
    for recon_path in recon_files:
        tag = re.search(r"reconstruction_(.+)\.csv$", recon_path).group(1)
        exact_path = os.path.join(data_dir, f"exact_{tag}.csv")
        if not os.path.exists(exact_path):
            raise FileNotFoundError(
                f"Found {recon_path} but missing matching {exact_path}"
            )

        exact    = load_grid(exact_path)
        computed = load_grid(recon_path)
        if exact.n != computed.n:
            print(f"  warning: skipping tag={tag} — "
                  f"exact has {exact.n} pts, reconstruction has {computed.n} pts "
                  f"(stale or mismatched files)")
            continue
        dev      = compute_deviation(exact, computed)
        stats    = deviation_stats(dev, exact.area)
        results.append({"tag": tag, "n": exact.n, **stats})

    results.sort(key=lambda r: r["n"])
    return results


def plot_convergence(data_dir: str,
                     title: str | None = None,
                     ax=None):
    """
    Plot L∞ and L2 errors vs number of grid points for all
    reconstruction / exact pairs found in *data_dir*.

    Uses a log-log scale.  Reference slopes O(N^{-1/2}) and O(N^{-1})
    are drawn as dashed grey lines to guide the eye.

    Returns
    -------
    fig, ax, results  (list of dicts from convergence_data)
    """
    results = convergence_data(data_dir)

    ns    = np.array([r["n"]     for r in results])
    linfs = np.array([r["l_inf"] for r in results])
    l2s   = np.array([r["l2"]   for r in results])

    if ax is None:
        fig, ax = plt.subplots(figsize=(WIDTH_1COL, WIDTH_1COL * 0.82))
    else:
        fig = ax.get_figure()

    ax.loglog(ns, linfs, "o-", color="tab:blue",   label=r"$L_\infty$")
    ax.loglog(ns, l2s,   "s-", color="tab:orange", label=r"$L_2$")

    # Reference slopes anchored at the first data point
    n0 = ns[0]
    for exp, label in [(-0.5, r"$O(N^{-1/2})$")]: #, (-1.0, r"$O(N^{-1})$")
        ref = linfs[0] * (ns / n0) ** exp
        ax.loglog(ns, ref, "--", color="gray", linewidth=0.8, label=label)

    ax.set_xlabel("grid points $N$")
    ax.set_ylabel("error")
    ax.set_title(title or "Convergence of potential reconstruction")
    ax.legend()
    ax.grid(True, which="both", linewidth=0.4, alpha=0.5)

    return fig, ax, results
