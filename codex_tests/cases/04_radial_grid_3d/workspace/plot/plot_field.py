#!/usr/bin/env python3
"""
CLI entry point — visualise solver output, or compare two outputs.

With one CSV the selected field is plotted (grid scatter, scalar map,
tangential panels, or quiver).  With two CSVs the point-wise deviation
``computed - exact`` is plotted along with L∞ / L₂ error norms
(replaces the old plot_grid.py + plot_compare.py pair).

Usage
-----
  # field plots (1 csv)
  python plot/plot_field.py results.csv                          # 3D grid points
  python plot/plot_field.py results.csv --field area             # 3D colourmap
  python plot/plot_field.py results.csv --field potential --view 2d
  python plot/plot_field.py results.csv --field tangential --view 2d
  python plot/plot_field.py results.csv --field quiver

  # deviation plots (2 csvs: exact first, computed second)
  python plot/plot_field.py exact.csv results.csv
  python plot/plot_field.py exact.csv results.csv --view 2d --log
  python plot/plot_field.py exact.csv results.csv --field grad_theta

  # save to file instead of opening a window
  python plot/plot_field.py results.csv --field potential --view 2d --save fig
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from plot.loader import load_grid
from plot.sphere_plot import (plot_grid_3d, plot_field_3d, plot_field_2d,
                              plot_tangential_2d, plot_tangential_3d,
                              plot_field_quiver_2d, plot_field_quiver_3d)
from plot.compare import (plot_deviation_3d, plot_deviation_2d,
                          compute_deviation, deviation_stats,
                          tangential_deviation_stats)
from plot.style import apply_style
from plot.cli import (add_map_args, add_title_args, add_save_arg,
                      resolve_cmap, finish)

# Fields only valid in single-file mode ('tangential' and 'quiver' are
# multi-component views; 'area' has no exact reference to deviate from).
_SINGLE_ONLY_FIELDS = ("area", "tangential", "quiver")


def parse_args():
    p = argparse.ArgumentParser(
        description="Plot solver output (1 CSV) or the deviation between "
                    "exact and computed output (2 CSVs)."
    )
    p.add_argument("csv", help="Path to solver output CSV")
    p.add_argument("csv2", nargs="?", default=None,
                   help="Optional second CSV (computed); the first is then "
                        "treated as the exact reference and the deviation "
                        "computed - exact is plotted")
    p.add_argument("--field", default=None,
                   choices=["area", "potential", "grad_r", "grad_phi",
                            "grad_theta", "tangential", "quiver"],
                   help="Field to visualise (default: uniform colour for "
                        "1 CSV, potential for 2 CSVs). 'tangential' shows "
                        "B_theta and B_phi side by side; 'quiver' shows the "
                        "full B vector (1-CSV mode only)")
    p.add_argument("--density", type=int, default=24,
                   help="Arrow density for --field quiver (default: 24)")
    p.add_argument("--log", action="store_true",
                   help="Deviation mode only: colour by signed-log of the "
                        "absolute error (magnitude log-scaled, sign shown "
                        "via diverging cmap)")
    add_map_args(p, cmap_note="; viridis for 3D quiver")
    add_title_args(p)
    add_save_arg(p)

    args = p.parse_args()

    if args.csv2:  # deviation mode
        if args.field in _SINGLE_ONLY_FIELDS:
            p.error(f"--field {args.field} is not available when comparing "
                    "two CSVs (choose potential / grad_r / grad_theta / "
                    "grad_phi)")
        if args.exact:
            p.error("--exact only applies when plotting a single CSV")
    elif args.log:
        p.error("--log requires two CSVs (deviation mode)")

    return args


def plot_single(args):
    """Field-plot mode: visualise one CSV."""
    print(f"Loading {args.csv} …")
    data = load_grid(args.csv)
    print(f"  {data.n} points loaded.")

    common = dict(exact=args.exact, grid=args.grid, bc=args.bc)

    if args.field == "tangential":
        cmap = resolve_cmap(args.cmap)
        if args.view == "2d":
            fig, _ = plot_tangential_2d(data, cmap=cmap, levels=args.levels,
                                        projection=args.projection, **common)
        else:
            fig, _ = plot_tangential_3d(data, cmap=cmap, **common)
    elif args.field == "quiver":
        if args.view == "2d":
            fig, _ = plot_field_quiver_2d(data, cmap=resolve_cmap(args.cmap),
                                          levels=args.levels,
                                          projection=args.projection,
                                          density=args.density, **common)
        else:
            fig, _ = plot_field_quiver_3d(data,
                                          cmap=resolve_cmap(args.cmap,
                                                            "viridis"),
                                          density=args.density, **common)
    elif args.view == "2d":
        if not args.field:
            print("--view 2d requires --field; defaulting to 'potential'.")
        fig, _ = plot_field_2d(data, field=args.field or "potential",
                               cmap=resolve_cmap(args.cmap),
                               levels=args.levels,
                               projection=args.projection, **common)
    elif args.field:
        fig, _ = plot_field_3d(data, field=args.field,
                               cmap=resolve_cmap(args.cmap), **common)
    else:
        fig, _ = plot_grid_3d(data, exact=args.exact, grid=args.grid)

    return fig


def plot_deviation(args):
    """Deviation mode: compare two CSVs (exact first, computed second)."""
    field = args.field or "potential"

    print(f"Loading exact:    {args.csv}")
    exact = load_grid(args.csv)
    print(f"  {exact.n} points.")

    print(f"Loading computed: {args.csv2}")
    computed = load_grid(args.csv2)
    print(f"  {computed.n} points.")

    dev   = compute_deviation(exact, computed, field)
    stats = deviation_stats(dev, exact.area)
    print(f"\nDeviation stats ({field}):")
    print(f"  L_inf = {stats['l_inf']:.6e}")
    print(f"  L2    = {stats['l2']:.6e}")
    print(f"  mean  = {stats['mean']:.6e}")

    # When comparing a tangential component, also report the combined
    # tangential-field deviation magnitude for context.
    if field in ("grad_theta", "grad_phi"):
        tang = tangential_deviation_stats(exact, computed)
        print(f"\nTangential field (combined |Δ| = "
              f"sqrt(Δgrad_theta² + Δgrad_phi²)):")
        print(f"  L_inf = {tang['combined']['l_inf']:.6e}")
        print(f"  L2    = {tang['combined']['l2']:.6e}")

    cmap = resolve_cmap(args.cmap)
    if args.view == "2d":
        fig, _, _ = plot_deviation_2d(exact, computed, field=field,
                                      cmap=cmap, levels=args.levels,
                                      projection=args.projection,
                                      log=args.log,
                                      grid=args.grid, bc=args.bc)
    else:
        fig, _, _ = plot_deviation_3d(exact, computed, field=field,
                                      cmap=cmap, log=args.log,
                                      grid=args.grid, bc=args.bc)
    return fig


def main():
    args = parse_args()
    apply_style()

    fig = plot_deviation(args) if args.csv2 else plot_single(args)
    finish(fig, args.save, raster=(args.view != "2d"))


if __name__ == "__main__":
    main()
