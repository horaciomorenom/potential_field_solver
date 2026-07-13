#!/usr/bin/env python3
"""
Compare exact and computed solver output and plot the deviation.

Usage
-----
  python plot/plot_compare.py results_exact.csv results.csv
  python plot/plot_compare.py results_exact.csv results.csv --view 2d
  python plot/plot_compare.py results_exact.csv results.csv --save deviation.png
"""
import argparse
import sys
import os
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(__file__))

from loader import load_grid
from compare import (plot_deviation_3d, plot_deviation_2d, deviation_stats,
                     compute_deviation, tangential_deviation_stats)
from style import apply_style, save_figure


def parse_args():
    p = argparse.ArgumentParser(description="Plot deviation between exact and computed potential.")
    p.add_argument("exact",    help="Path to exact solution CSV")
    p.add_argument("computed", help="Path to computed solution CSV")
    p.add_argument("--field",  default="potential",
                   choices=["potential", "grad_r", "grad_theta", "grad_phi"],
                   help="Field to compare (default: potential)")
    p.add_argument("--view",   default="3d", choices=["2d", "3d"],
                   help="2d = lat/lon map, 3d = sphere scatter (default: 3d)")
    p.add_argument("--cmap",   default="RdBu_r",
                   help="Matplotlib colormap (default: RdBu_r)")
    p.add_argument("--levels", type=int, default=20,
                   help="Contour levels for --view 2d (default: 20)")
    p.add_argument("--projection", default="latlon",
                   choices=["latlon", "mollweide", "hammer"],
                   help="Map projection for --view 2d (default: latlon)")
    p.add_argument("--log", action="store_true",
                   help="Colour by signed-log of the absolute error "
                        "(magnitude log-scaled, sign shown via diverging cmap)")
    p.add_argument("--grid", default=None, metavar="TYPE",
                   help="Grid type to show in the title (e.g. 'icosahedral', "
                        "'uniform'). Omit to leave the grid type out of the title.")
    p.add_argument("--bc", default=None, metavar="TYPE",
                   help="Boundary-condition / potential type to show in the "
                        "title (e.g. 'Dipole'). Omit to leave it out of the title.")
    p.add_argument("--save",   default=None, metavar="FILE",
                   help="Save figure to FILE instead of showing it")
    return p.parse_args()


def main():
    apply_style()
    args = parse_args()

    print(f"Loading exact:    {args.exact}")
    exact = load_grid(args.exact)
    print(f"  {exact.n} points.")

    print(f"Loading computed: {args.computed}")
    computed = load_grid(args.computed)
    print(f"  {computed.n} points.")

    dev   = compute_deviation(exact, computed, args.field)
    stats = deviation_stats(dev, exact.area)
    print(f"\nDeviation stats ({args.field}):")
    print(f"  L_inf = {stats['l_inf']:.6e}")
    print(f"  L2    = {stats['l2']:.6e}")
    print(f"  mean  = {stats['mean']:.6e}")

    # When comparing a tangential component, also report the combined
    # tangential-field deviation magnitude for context.
    if args.field in ("grad_theta", "grad_phi"):
        tang = tangential_deviation_stats(exact, computed)
        print(f"\nTangential field (combined |Δ| = "
              f"sqrt(Δgrad_theta² + Δgrad_phi²)):")
        print(f"  L_inf = {tang['combined']['l_inf']:.6e}")
        print(f"  L2    = {tang['combined']['l2']:.6e}")

    if args.view == "2d":
        fig, ax, _ = plot_deviation_2d(exact, computed, field=args.field,
                                       cmap=args.cmap, levels=args.levels,
                                       projection=args.projection,
                                       log=args.log,
                                       grid=args.grid, bc=args.bc)
    else:
        fig, ax, _ = plot_deviation_3d(exact, computed, field=args.field,
                                       cmap=args.cmap, log=args.log,
                                       grid=args.grid, bc=args.bc)

    if args.save:
        out = save_figure(fig, args.save, raster=(args.view != "2d"))
        print(f"\nSaved to {out}")
    else:
        plt.show()


if __name__ == "__main__":
    main()
