#!/usr/bin/env python3
"""
CLI entry point — two field-line traces side by side in one figure.

For comparing solvers on the same seeds: both panels share the camera, the
axis limits and one legend, so the only thing that can differ between them is
the field. Titles are deliberately bare — the panel label names the code and
nothing else, since the caption carries the rest.

Usage
-----
  python plot/plot_fieldlines_pair.py a.csv b.csv --labels "Boundary Integral Solver" pfsspy
  python plot/plot_fieldlines_pair.py a.csv b.csv --surface sa.csv sb.csv \
         --save plots/pair.png
"""
import argparse
import os
import sys

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from plot.loader import load_grid
from plot.sphere_plot import plot_sphere_wireframe
from plot.style import apply_style, figsize, WIDTH_2COL
from plot.cli import add_save_arg, resolve_cmap, finish
from plot.plot_fieldlines import _STATUS_COLORS, load_lines, _install_occlusion


def parse_args():
    p = argparse.ArgumentParser(
        description="Plot two field-line traces side by side on shared axes.")
    p.add_argument("csv", nargs=2, help="Two field-line CSVs (left, right)")
    p.add_argument("--labels", nargs=2,
                   default=["Boundary Integral Solver", "pfsspy"],
                   help="Panel labels (default: 'Boundary Integral Solver' "
                        "'pfsspy')")
    p.add_argument("--surface", nargs=2, default=None, metavar="CSV",
                   help="Surface CSV per panel; scatters grad_r (B_r) under "
                        "the lines")
    p.add_argument("--cmap", default=None,
                   help="Colormap for the --surface underlay (default: RdBu_r)")
    p.add_argument("--rmax", type=float, default=None,
                   help="Axis half-width, shared by both panels (default: "
                        "from the data, so the two stay comparable)")
    p.add_argument("--view", nargs=2, type=float, default=None,
                   metavar=("ELEV", "AZIM"),
                   help="Camera elevation and azimuth in degrees, applied to "
                        "both panels (default: matplotlib's 30 -60). Add 180 "
                        "to the azimuth for the far side of the Sun.")
    p.add_argument("--panel-letters", action="store_true",
                   help="Prefix the panel labels with (a) / (b)")
    p.add_argument("--axes", action="store_true",
                   help="Draw the x/y/z axes. Off by default: the sphere sets "
                        "the scale and the axes only cost space.")
    add_save_arg(p)
    return p.parse_args()


def draw_panel(fig, ax, csv, surface, cmap, rmax, axes, view=None):
    """Draw one trace set into ``ax``. Returns its statuses."""
    lines, statuses = load_lines(csv)

    # Set the camera before anything else: the occlusion mask is computed from
    # the view direction, so it has to be installed against the final one.
    if view is not None:
        ax.view_init(elev=view[0], azim=view[1])

    surf_artist = surf_data = None
    if surface:
        surf = load_grid(surface)
        vmax = np.abs(surf.grad_r).max()
        surf_artist = ax.scatter(surf.x, surf.y, surf.z, c=surf.grad_r,
                                 cmap=resolve_cmap(cmap), vmin=-vmax,
                                 vmax=vmax, s=2, alpha=0.6, linewidths=0,
                                 zorder=1)
        surf_data = (np.asarray(surf.x), np.asarray(surf.y),
                     np.asarray(surf.z))
    else:
        plot_sphere_wireframe(ax)

    artists = []
    for line, status in zip(lines, statuses):
        artists += ax.plot(line["x"], line["y"], line["z"],
                           color=_STATUS_COLORS.get(status, "#BBBBBB"),
                           linewidth=0.7, zorder=2)

    if surf_artist is not None:
        data = [(np.array(l["x"]), np.array(l["y"]), np.array(l["z"]))
                for l in lines]
        _install_occlusion(fig, ax, artists, data, surf_artist, surf_data)

    ax.set_xlim(-rmax, rmax)
    ax.set_ylim(-rmax, rmax)
    ax.set_zlim(-rmax, rmax)
    # zoom: mplot3d sizes its box for the axis labels, so an axis-free panel
    # sits in a fraction of the space it was given. Scale it back up.
    ax.set_box_aspect((1, 1, 1), zoom=1.0 if axes else 1.45)

    if axes:
        # Strip the panes and keep three ticks per axis — enough to read the
        # scale without the dashed box, which is pure ink at this size.
        ax.grid(False)
        for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
            axis.set_pane_color((1.0, 1.0, 1.0, 0.0))
            axis.line.set_color("0.6")
            axis.set_ticks([-2, 0, 2])
            axis.set_tick_params(labelsize=6, colors="0.35", pad=-2)
        ax.set_xlabel("x", fontsize=7, labelpad=-8)
        ax.set_ylabel("y", fontsize=7, labelpad=-8)
        ax.set_zlabel("z", fontsize=7, labelpad=-8)
    else:
        # The sphere is the scale: r = 1 is the photosphere and every open
        # line ends at R_ss = 2.5, so axes earn no space in a figure this size.
        ax.set_axis_off()
    return lines, statuses


def main():
    args = parse_args()
    apply_style()

    # One radius for both panels: different limits would make identical
    # traces look different, which is the one thing this figure must not do.
    rmax = args.rmax
    if rmax is None:
        rmax = 1.05 * max(
            np.sqrt(l["x"]**2 + l["y"]**2 + l["z"]**2).max()
            for csv in args.csv for l in load_lines(csv)[0])

    fig, axes = plt.subplots(1, 2, figsize=figsize(WIDTH_2COL, 0.46),
                             subplot_kw={"projection": "3d"})

    all_statuses = []
    for i, (ax, csv) in enumerate(zip(axes, args.csv)):
        print(f"Loading {csv} …")
        surface = args.surface[i] if args.surface else None
        lines, statuses = draw_panel(fig, ax, csv, surface, args.cmap,
                                     rmax, args.axes, args.view)
        print(f"  {len(lines)} field lines, "
              f"{statuses.count('closed')} closed, "
              f"{statuses.count('open')} open.")
        all_statuses.append(statuses)

        label = args.labels[i]
        if args.panel_letters:
            label = f"({'ab'[i]}) {label}"
        ax.set_title(label, fontsize=9)

    present = [s for s in ("closed", "open", "truncated", "null")
               if any(s in st for st in all_statuses)]
    fig.legend(handles=[Line2D([], [], color=_STATUS_COLORS[s], label=s)
                        for s in present],
               loc="lower center", ncol=len(present), fontsize=8,
               frameon=False, bbox_to_anchor=(0.5, -0.01))

    # Negative wspace: mplot3d reserves a wide margin for the box that is
    # empty once the panes are gone, so the panels have to be pulled together.
    fig.subplots_adjust(left=-0.04, right=1.04, wspace=-0.06,
                        bottom=0.06, top=0.92)
    finish(fig, args.save, raster=True)


if __name__ == "__main__":
    main()
