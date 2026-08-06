#!/usr/bin/env python3
"""
CLI entry point — visualise traced magnetic field lines in 3D.

Reads the fieldline_trace module's CSV (columns line_id,s,x,y,z,bx,by,bz)
and its companion ``<stem>_lines.txt`` manifest (line statuses and seeds).

Usage
-----
  python plot/plot_fieldlines.py outputs/solver/fieldlines_dipole.csv
  python plot/plot_fieldlines.py fieldlines.csv --color bmag
  python plot/plot_fieldlines.py fieldlines.csv --surface results.csv
  python plot/plot_fieldlines.py fieldlines.csv --save fig
"""
import argparse
import os
import sys

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from plot.loader import load_grid
from plot.sphere_plot import plot_sphere_wireframe, _make_ax
from plot.style import apply_style
from plot.cli import add_save_arg, resolve_cmap, finish

# Status colours: colour-blind-safe pair (Tol bright) + neutral for the rest;
# the legend carries the identity so it is never colour-alone.
_STATUS_COLORS = {"closed": "#4477AA", "open": "#EE6677",
                  "truncated": "#BBBBBB", "null": "#BBBBBB"}


def parse_args():
    p = argparse.ArgumentParser(
        description="Plot traced magnetic field lines over the source sphere.")
    p.add_argument("csv", help="Field-line CSV from the fieldline_trace module")
    p.add_argument("--surface", default=None, metavar="CSV",
                   help="Solver surface CSV; scatters its grad_r (B_r) on the "
                        "sphere under the lines")
    p.add_argument("--color", default="status",
                   choices=["status", "bmag", "line"],
                   help="Line colouring: by open/closed status (default), by "
                        "mean |B| along the line, or one colour per line")
    p.add_argument("--cmap", default=None,
                   help="Colormap for --color bmag (default: viridis) and the "
                        "--surface underlay (default: RdBu_r)")
    p.add_argument("--rmax", type=float, default=None,
                   help="Axis half-width (default: from the data)")
    p.add_argument("--source", default=None, metavar="NAME",
                   help="Code that produced B, named in the title (e.g. "
                        "'potential_solver', 'pfsspy'). Two runs of the same "
                        "seeds differ only by this, so the figures are "
                        "otherwise indistinguishable.")
    add_save_arg(p)
    return p.parse_args()


def load_lines(path):
    """Return (list of per-line record arrays, list of statuses)."""
    data = np.genfromtxt(path, delimiter=",", names=True)
    ids = data["line_id"].astype(int)
    lines = [data[ids == i] for i in np.unique(ids)]

    stem, _ = os.path.splitext(path)
    manifest = stem + "_lines.txt"
    statuses = None
    if os.path.exists(manifest):
        rows = np.genfromtxt(manifest, dtype=None, encoding=None, ndmin=1)
        statuses = [str(r[1]) for r in rows]
    else:
        print(f"Manifest {manifest} not found; statuses unavailable.")
        statuses = ["unknown"] * len(lines)
    return lines, statuses


def _view_direction(ax):
    """Unit vector pointing from the scene toward the camera."""
    elev = np.deg2rad(ax.elev)
    azim = np.deg2rad(ax.azim)
    return np.array([np.cos(elev) * np.cos(azim),
                     np.cos(elev) * np.sin(azim),
                     np.sin(elev)])


def _occluded(x, y, z, d, radius=0.995):
    """True where a point is hidden behind the (opaque) source sphere.

    A point p is occluded when the ray from p toward the camera direction d
    hits the sphere: its distance from the view axis is below the radius AND
    the sphere lies in front of it. The radius is slightly under 1 so line
    footpoints sitting on the surface stay visible.
    """
    s = x * d[0] + y * d[1] + z * d[2]
    h2 = x * x + y * y + z * z - s * s
    return (h2 < radius**2) & (s < np.sqrt(np.maximum(radius**2 - h2, 0.0)))


def _install_occlusion(fig, ax, line_artists, line_data, surf_artist,
                       surf_data):
    """Hide line segments (and far-side surface points) behind the sphere.

    matplotlib's 3-D renderer depth-sorts whole artists, so a field line
    whose mean depth is behind the sphere is drawn entirely under the
    surface even where it passes in front. Instead: draw lines above the
    surface unconditionally (computed_zorder off) and NaN-mask the vertices
    that are genuinely occluded, recomputing when the view is rotated.
    """
    ax.computed_zorder = False
    state = {"view": None}

    def restyle(_event=None):
        view = (ax.elev, ax.azim)
        if view == state["view"]:
            return
        state["view"] = view
        d = _view_direction(ax)
        for artist, (x, y, z) in zip(line_artists, line_data):
            xm = np.where(_occluded(x, y, z, d), np.nan, x)
            artist.set_data_3d(xm, y, z)
        if surf_artist is not None:
            x, y, z = surf_data
            s = x * d[0] + y * d[1] + z * d[2]
            xm = np.where(s < 0, np.nan, x)  # cull the far hemisphere
            surf_artist._offsets3d = (xm, y, z)
        fig.canvas.draw_idle()

    restyle()
    fig.canvas.mpl_connect("button_release_event", restyle)
    fig.canvas.mpl_connect("motion_notify_event", restyle)


def main():
    args = parse_args()
    apply_style()

    print(f"Loading {args.csv} …")
    lines, statuses = load_lines(args.csv)
    print(f"  {len(lines)} field lines loaded.")

    fig, ax = _make_ax(None)

    surf_artist = None
    surf_data = None
    if args.surface:
        surf = load_grid(args.surface)
        vmax = np.abs(surf.grad_r).max()
        surf_artist = ax.scatter(surf.x, surf.y, surf.z, c=surf.grad_r,
                                 cmap=resolve_cmap(args.cmap),
                                 vmin=-vmax, vmax=vmax,
                                 s=2, alpha=0.6, linewidths=0, zorder=1)
        surf_data = (np.asarray(surf.x), np.asarray(surf.y),
                     np.asarray(surf.z))
    else:
        plot_sphere_wireframe(ax)

    line_artists = []
    if args.color == "bmag":
        bmean = [np.mean(np.sqrt(l["bx"]**2 + l["by"]**2 + l["bz"]**2))
                 for l in lines]
        norm = plt.Normalize(min(bmean), max(bmean))
        cmap = plt.get_cmap(resolve_cmap(args.cmap, "viridis"))
        for line, b in zip(lines, bmean):
            line_artists += ax.plot(line["x"], line["y"], line["z"],
                                    color=cmap(norm(b)), linewidth=0.8,
                                    zorder=2)
        fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), ax=ax,
                     label=r"mean $|B|$ along line", shrink=0.7, pad=0.05)
    elif args.color == "line":
        for line in lines:
            line_artists += ax.plot(line["x"], line["y"], line["z"],
                                    linewidth=0.8, zorder=2)
    else:  # status
        for line, status in zip(lines, statuses):
            line_artists += ax.plot(line["x"], line["y"], line["z"],
                                    color=_STATUS_COLORS.get(status,
                                                             "#BBBBBB"),
                                    linewidth=0.8, zorder=2)
        present = [s for s in ("closed", "open", "truncated", "null")
                   if s in statuses]
        ax.legend(handles=[Line2D([], [], color=_STATUS_COLORS[s], label=s)
                           for s in present],
                  loc="upper left", fontsize=7)

    # Occlusion only makes sense against an opaque surface; the wireframe
    # sphere is meant to be seen through.
    if surf_artist is not None:
        line_data = [(np.array(l["x"]), np.array(l["y"]), np.array(l["z"]))
                     for l in lines]
        _install_occlusion(fig, ax, line_artists, line_data, surf_artist,
                           surf_data)

    rmax = args.rmax or 1.05 * max(
        np.sqrt(l["x"]**2 + l["y"]**2 + l["z"]**2).max() for l in lines)
    ax.set_xlim(-rmax, rmax)
    ax.set_ylim(-rmax, rmax)
    ax.set_zlim(-rmax, rmax)
    ax.set_box_aspect((1, 1, 1))
    ax.set_xlabel("x", fontsize=7)
    ax.set_ylabel("y", fontsize=7)
    ax.set_zlabel("z", fontsize=7)
    n_closed = statuses.count("closed")
    n_open = statuses.count("open")
    title = f"{len(lines)} field lines ({n_closed} closed, {n_open} open)"
    if args.source:
        title = f"B from {args.source}\n" + title
    ax.set_title(title)

    finish(fig, args.save, raster=True)


if __name__ == "__main__":
    main()
