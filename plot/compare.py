"""Deviation analysis between exact and computed potential fields."""
import glob
import os
import re
import warnings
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
                               _interp_to_regular_grid,
                               _grid_suffix, _bc_prefix)
except ImportError:
    from sphere_plot import (plot_sphere_wireframe, _style_sphere_axes,
                              _make_ax, _make_ax_2d,
                              _build_ll_triangulation,
                              _interp_to_regular_grid,
                              _grid_suffix, _bc_prefix)


# ---------------------------------------------------------------------------
# Field metadata: math symbol used for colorbar/title labels, per CSV column.
# ---------------------------------------------------------------------------
FIELD_META = {
    "potential":  {"name": r"$\Psi$",            "sym": r"\Psi"},
    "grad_r":     {"name": r"$B_r$",  "sym": r"B_r"},
    "grad_theta": {"name": r"$B_\theta$",        "sym": r"B_\theta"},
    "grad_phi":   {"name": r"$B_\phi$",          "sym": r"B_\phi"},
}

# Field columns that make up the tangential field.
TANGENTIAL_FIELDS = ("grad_theta", "grad_phi")


# ---------------------------------------------------------------------------
# Deviation computation
# ---------------------------------------------------------------------------

def compute_deviation(exact: GridData, computed: GridData,
                      field: str = "potential") -> np.ndarray:
    """Return point-wise deviation: computed.<field> - exact.<field>."""
    if exact.n != computed.n:
        raise ValueError(
            f"Grid size mismatch: exact has {exact.n} points, "
            f"computed has {computed.n} points."
        )
    return computed.field(field) - exact.field(field)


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


def tangential_deviation_stats(exact: GridData, computed: GridData) -> dict:
    """
    Error norms for the tangential field (grad_theta, grad_phi).

    The exact reference is produced by the ``exact_tangential_field`` module,
    which uses the same metric-free convention as the finite-difference
    ``tangential_field`` module (grad_theta = d(psi)/d(theta),
    grad_phi = d(psi)/d(phi)). Both must therefore be compared component-wise.

    Returns a dict with:
      grad_theta : per-component stats dict (l_inf / l2 / mean)
      grad_phi   : per-component stats dict (l_inf / l2 / mean)
      combined   : stats dict for the deviation-vector magnitude
                   |Δ| = sqrt(Δgrad_theta^2 + Δgrad_phi^2)
    """
    dth = compute_deviation(exact, computed, "grad_theta")
    dph = compute_deviation(exact, computed, "grad_phi")
    mag = np.sqrt(dth**2 + dph**2)
    return {
        "grad_theta": deviation_stats(dth, exact.area),
        "grad_phi":   deviation_stats(dph, exact.area),
        "combined":   deviation_stats(mag, exact.area),
    }


# ---------------------------------------------------------------------------
# Plot functions
# ---------------------------------------------------------------------------

def _auto_decades(dev: np.ndarray, lo_pct: float = 1.0,
                  clip=(1.0, 6.0)) -> float:
    """
    Estimate how many orders of magnitude the deviation spans, for use as the
    dynamic range of a signed-log colour scale.

    Uses the ratio of the peak |dev| to a robust noise floor (the *lo_pct*
    percentile of the non-zero magnitudes) so a few near-zero points don't
    inflate the range. Rounded to a whole number and clipped to *clip*.
    """
    a = np.abs(dev)
    nz = a[a > 0]
    peak = a.max() if a.size else 0.0
    if peak == 0 or nz.size == 0:
        return clip[0]
    floor = np.percentile(nz, lo_pct)
    decades = np.log10(peak / floor) if floor > 0 else clip[1]
    return float(np.clip(round(decades), *clip))


def _signed_log(dev: np.ndarray, decades: float | None = None):
    """
    Signed-log transform of a deviation array for log-scaled error plots.

    Returns ``sign(dev) * log10(1 + |dev| / linthresh)`` so the magnitude is
    compressed logarithmically while the sign (positive vs negative deviation)
    is preserved for use with a diverging colormap. ``linthresh`` is set to
    span ``decades`` orders of magnitude below the peak deviation; when
    *decades* is None it is derived automatically from the data range via
    :func:`_auto_decades`.

    Returns
    -------
    values   : transformed array
    vmax     : symmetric colour limit (so vmin = -vmax)
    linthresh: linear threshold used (the smallest resolved |dev|)
    decades  : decade span actually used
    """
    peak = np.max(np.abs(dev))
    if peak == 0:
        return np.zeros_like(dev), 1.0, 1.0, 1.0
    if decades is None:
        decades = _auto_decades(dev)
    linthresh = peak * 10.0 ** (-decades)
    values = np.sign(dev) * np.log10(1.0 + np.abs(dev) / linthresh)
    return values, np.max(np.abs(values)), linthresh, decades


def _log_cbar_label(sym: str) -> str:
    """Colorbar label for a signed-log deviation plot."""
    return (rf"$\mathrm{{sgn}}(\Delta)\,\log_{{10}}\,"
            rf"|{{{sym}}}_\mathrm{{computed}} - {{{sym}}}_\mathrm{{exact}}|$")


def _warn_if_oversaturated(dev: np.ndarray, log: bool, *,
                           hi_pct: float = 99.0, ratio: float = 10.0) -> None:
    """
    Warn when a few extreme outliers dominate the (symmetric) colour scale,
    compressing the bulk of the map toward the centre — i.e. the colorbar is
    oversaturated by outliers. Compares the peak |dev| to the *hi_pct*
    percentile; warns if their ratio exceeds *ratio*.
    """
    a = np.abs(dev)
    if a.size == 0:
        return
    peak = a.max()
    bulk = np.percentile(a, hi_pct)
    if peak == 0 or bulk == 0 or peak / bulk <= ratio:
        return
    n_out = int(np.count_nonzero(a > bulk))
    msg = (f"colorbar oversaturated: peak |deviation| ({peak:.2e}) is "
           f"{peak / bulk:.0f}x the {hi_pct:g}th-percentile ({bulk:.2e}); "
           f"{n_out} outlier point(s) dominate the scale and wash out the "
           f"rest of the map.")
    if not log:
        msg += " Pass log=True (--log) for a signed-log scale."
    warnings.warn(msg, stacklevel=2)


def plot_deviation_3d(exact: GridData, computed: GridData,
                      field: str = "potential",
                      cmap: str = "RdBu_r",
                      point_size: float = 12.0,
                      wireframe: bool = True,
                      title: str | None = None,
                      log: bool = False,
                      ax=None,
                      grid: str | None = None,
                      bc: str | None = None):
    """
    Scatter-plot the sphere coloured by (computed - exact) for *field*.

    *field* is any CSV column (e.g. "potential", "grad_theta", "grad_phi").
    When *log* is True the colour encodes a signed-log transform of the
    deviation: the magnitude is log-scaled while the sign (positive vs
    negative) is retained via the diverging colormap.

    Returns
    -------
    fig, ax, deviation array
    """
    meta = FIELD_META.get(field, {"name": field, "sym": field})
    dev = compute_deviation(exact, computed, field)
    fig, ax = _make_ax(ax)

    if wireframe:
        plot_sphere_wireframe(ax)

    _warn_if_oversaturated(dev, log)
    if log:
        cvals, vmax, _, _ = _signed_log(dev)
        cbar_label = _log_cbar_label(meta['sym'])
    else:
        cvals = dev
        vmax = np.max(np.abs(dev)) or 1.0   # identical fields: avoid vmin==vmax
        cbar_label = (rf"${{{meta['sym']}}}_\mathrm{{computed}} - "
                      rf"{{{meta['sym']}}}_\mathrm{{exact}}$")
    sc = ax.scatter(exact.x, exact.y, exact.z,
                    s=point_size, c=cvals,
                    cmap=cmap, vmin=-vmax, vmax=vmax, depthshade=True)
    fig.colorbar(sc, ax=ax, shrink=0.6, pad=0.1, label=cbar_label)

    stats = deviation_stats(dev, exact.area)
    scale_label = " (signed log)" if log else ""
    ax.set_title(
        title or (
            f"{_bc_prefix(bc)}{meta['name']} deviation{scale_label}"
            f"{_grid_suffix(grid)}  ({exact.n} pts)\n"
            f"$L_\\infty$={stats['l_inf']:.2e}   "
            f"$L_2$={stats['l2']:.2e}"
        ),
    )
    _style_sphere_axes(ax)
    return fig, ax, dev


def plot_deviation_2d(exact: GridData, computed: GridData,
                      field: str = "potential",
                      cmap: str = "RdBu_r",
                      levels: int = 20,
                      title: str | None = None,
                      projection: str = "latlon",
                      log: bool = False,
                      ax=None,
                      grid: str | None = None,
                      bc: str | None = None):
    """
    Filled-contour lat/lon map of (computed - exact) for *field*.

    Parameters
    ----------
    field      : any CSV column (e.g. "potential", "grad_theta", "grad_phi")
    projection : "latlon" (equirectangular), "mollweide", or "hammer"
    log        : colour by a signed-log transform of the deviation (magnitude
                 log-scaled, sign retained via the diverging colormap)

    Returns
    -------
    fig, ax, deviation array
    """
    if not np.any(exact.z != 0):
        raise ValueError("--view 2d requires a spherical grid (z != 0).")

    meta = FIELD_META.get(field, {"name": field, "sym": field})
    dev = compute_deviation(exact, computed, field)
    projected = projection in ("mollweide", "hammer")
    fig, ax = _make_ax_2d(ax, projection=projection if projected else None)

    lon = np.degrees(np.arctan2(exact.y, exact.x))
    lat = np.degrees(np.arcsin(np.clip(exact.z, -1.0, 1.0)))
    tri, dev_aug = _build_ll_triangulation(lon, lat, dev)

    _warn_if_oversaturated(dev, log)
    if log:
        dev_aug, vmax, _, _ = _signed_log(dev_aug)
        cbar_label = _log_cbar_label(meta['sym'])
    else:
        vmax = np.max(np.abs(dev)) or 1.0   # identical fields: avoid vmin==vmax
        cbar_label = (rf"${{{meta['sym']}}}_\mathrm{{computed}} - "
                      rf"{{{meta['sym']}}}_\mathrm{{exact}}$")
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

    fig.colorbar(tc, ax=ax, shrink=0.8, pad=0.02, label=cbar_label)

    stats = deviation_stats(dev, exact.area)
    scale_label = " (signed log)" if log else ""
    ax.set_title(
        title or (
            f"{_bc_prefix(bc)}{meta['name']} deviation{scale_label}"
            f"{_grid_suffix(grid)}  ({exact.n} pts)\n"
            f"$L_\\infty$={stats['l_inf']:.2e}   "
            f"$L_2$={stats['l2']:.2e}"
        ),
    )
    return fig, ax, dev


# ---------------------------------------------------------------------------
# Convergence analysis across grid levels
# ---------------------------------------------------------------------------

def convergence_data(data_dir: str, field: str = "potential") -> list[dict]:
    """
    Scan *data_dir* for pairs of ``reconstruction_<tag>.csv`` /
    ``exact_<tag>.csv``, compute error norms for each pair, and return
    a list of result dicts sorted by ascending point count.

    *field* selects the CSV column to measure (e.g. "potential",
    "grad_theta", "grad_phi"). Pass "tangential" for the combined
    tangential-field deviation magnitude.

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
        if field == "tangential":
            stats = tangential_deviation_stats(exact, computed)["combined"]
        else:
            stats = deviation_stats(
                compute_deviation(exact, computed, field), exact.area)
        results.append({"tag": tag, "n": exact.n, **stats})

    results.sort(key=lambda r: r["n"])
    return results


def plot_convergence(data_dir: str,
                     field: str = "potential",
                     title: str | None = None,
                     ax=None):
    """
    Plot L∞ and L2 errors vs number of grid points for all
    reconstruction / exact pairs found in *data_dir*.

    *field* selects the measured CSV column (e.g. "potential",
    "grad_theta", "grad_phi", or "tangential" for the combined magnitude).

    Uses a log-log scale.  Reference slopes O(N^{-1/2}) and O(N^{-1})
    are drawn as dashed grey lines to guide the eye.

    Returns
    -------
    fig, ax, results  (list of dicts from convergence_data)
    """
    results = convergence_data(data_dir, field=field)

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

    field_name = (FIELD_META.get(field, {}).get("name")
                  if field != "tangential" else "tangential field")
    ax.set_xlabel("grid points $N$")
    ax.set_ylabel("error")
    ax.set_title(title or
                 f"Convergence of {field_name or field} reconstruction")
    ax.legend()
    ax.grid(True, which="both", linewidth=0.4, alpha=0.5)

    return fig, ax, results
