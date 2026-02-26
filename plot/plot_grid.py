#!/usr/bin/env python3
"""
CLI entry point — visualise icosahedral grid output from potential_solver.

Usage
-----
  python plot/plot_grid.py build/executables/icos_results.csv
  python plot/plot_grid.py build/executables/icos_results.csv --field area
  python plot/plot_grid.py build/executables/icos_results.csv --save fig.png
"""
import argparse
import sys
import os
import matplotlib.pyplot as plt

# Allow running as `python plot/plot_grid.py` from the project root
sys.path.insert(0, os.path.dirname(__file__))

from loader import load_grid
from sphere_plot import plot_grid_3d, plot_field_3d


def parse_args():
    p = argparse.ArgumentParser(description="Plot solver grid output in 3D.")
    p.add_argument("csv", help="Path to solver output CSV")
    p.add_argument("--field", default=None,
                   choices=["area", "potential", "grad_x", "grad_y"],
                   help="Colour points by this field (default: uniform colour)")
    p.add_argument("--cmap", default="viridis",
                   help="Matplotlib colormap for --field (default: viridis)")
    p.add_argument("--save", default=None, metavar="FILE",
                   help="Save figure to FILE instead of showing it")
    return p.parse_args()


def main():
    args = parse_args()

    print(f"Loading {args.csv} …")
    data = load_grid(args.csv)
    print(f"  {data.n} points loaded.")

    if args.field:
        fig, ax = plot_field_3d(data, field=args.field, cmap=args.cmap)
    else:
        fig, ax = plot_grid_3d(data)

    if args.save:
        fig.savefig(args.save, dpi=150, bbox_inches="tight")
        print(f"Saved to {args.save}")
    else:
        plt.show()


if __name__ == "__main__":
    main()
