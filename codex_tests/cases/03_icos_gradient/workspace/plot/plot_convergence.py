#!/usr/bin/env python3
"""
Plot L∞ and L2 convergence errors from a directory of solver output files.

Expected files in the directory:
  reconstruction_<n>.csv   — reconstructed potential at level/step n
  exact_<n>.csv            — exact dipole potential at level/step n
  run_info.txt             — simulation metadata written by the convergence scripts

Usage
-----
  python plot/plot_convergence.py data/
  python plot/plot_convergence.py data/ --save convergence.png
"""
import argparse
import sys
import os
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(__file__))

from compare import convergence_data, plot_convergence
from metadata import read_run_info, build_title
from style import apply_style, save_figure


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def parse_args():
    p = argparse.ArgumentParser(description="Plot convergence of potential reconstruction.")
    p.add_argument("data_dir", help="Directory containing reconstruction_n.csv / exact_n.csv pairs")
    p.add_argument("--field", default="potential",
                   choices=["potential", "grad_r", "grad_theta", "grad_phi",
                            "tangential"],
                   help="Field to measure; 'tangential' = combined "
                        "tangential-field magnitude (default: potential)")
    p.add_argument("--save", default=None, metavar="FILE",
                   help="Save figure to FILE instead of showing it")
    return p.parse_args()


def main():
    apply_style()
    args = parse_args()

    info  = read_run_info(args.data_dir)
    title = build_title(info, "Convergence")

    fig, ax, results = plot_convergence(args.data_dir, field=args.field,
                                        title=title)

    print(f"{'level/tag':<12} {'N points':>10} {'L_inf':>12} {'L2':>12}")
    print("-" * 50)
    for r in results:
        print(f"{r['tag']:<12} {r['n']:>10} {r['l_inf']:>12.4e} {r['l2']:>12.4e}")

    if args.save:
        out = save_figure(fig, args.save)
        print(f"\nSaved to {out}")
    else:
        plt.show()


if __name__ == "__main__":
    main()
