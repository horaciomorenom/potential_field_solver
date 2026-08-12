#!/usr/bin/env python3
"""
CLI entry point — visualise icosahedral grid output from potential_solver.

Usage
-----
  python plot/plot_grid.py results.csv                          # 3D grid points
  python plot/plot_grid.py results.csv --field area             # 3D colourmap
  python plot/plot_grid.py results.csv --field area --view 2d   # 2D lat/lon map
  python plot/plot_grid.py results.csv --field area --save fig.png
"""
import argparse
import sys
import os
import matplotlib.pyplot as plt

# Allow running as `python plot/plot_grid.py` from the project root
sys.path.insert(0, os.path.dirname(__file__))

from loader import load_grid
from sphere_plot import plot_grid_3d, plot_field_3d, plot_field_2d
from style import apply_style, SAVEFIG_KW


def parse_args():
    p = argparse.ArgumentParser(description="Plot solver grid output.")
    p.add_argument("csv", help="Path to solver output CSV")
    p.add_argument("--field", default=None,
                   choices=["area", "potential", "grad_r", "grad_phi", "grad_theta"],
                   help="Field to visualise (default: uniform colour, 3D only)")
    p.add_argument("--view", default="3d", choices=["2d", "3d"],
                   help="2d = filled-contour lat/lon map, 3d = sphere scatter (default: 3d)")
    p.add_argument("--cmap", default=None,
                   help="Matplotlib colormap (default: RdBu_r for 2d, viridis for 3d)")
    p.add_argument("--levels", type=int, default=20,
                   help="Number of contour levels for --view 2d (default: 20)")
    p.add_argument("--projection", default="latlon",
                   choices=["latlon", "mollweide", "hammer"],
                   help="Map projection for --view 2d (default: latlon)")
    p.add_argument("--save", default=None, metavar="FILE",
                   help="Save figure to FILE instead of showing it")
    return p.parse_args()


def main():
    apply_style()
    args = parse_args()

    print(f"Loading {args.csv} …")
    data = load_grid(args.csv)
    print(f"  {data.n} points loaded.")

    if args.view == "2d":
        if not args.field:
            print("--view 2d requires --field; defaulting to 'potential'.")
        cmap = args.cmap or "RdBu_r"
        fig, ax = plot_field_2d(data,
                                field=args.field or "potential",
                                cmap=cmap,
                                levels=args.levels,
                                projection=args.projection)
    else:
        cmap = args.cmap or "viridis"
        if args.field:
            fig, ax = plot_field_3d(data, field=args.field, cmap=cmap)
        else:
            fig, ax = plot_grid_3d(data)

    if args.save:
        fig.savefig(args.save, **SAVEFIG_KW)
        print(f"Saved to {args.save}")
    else:
        plt.show()


if __name__ == "__main__":
    main()
