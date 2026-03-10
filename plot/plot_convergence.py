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
from style import apply_style, SAVEFIG_KW


# ---------------------------------------------------------------------------
# run_info.txt helpers
# ---------------------------------------------------------------------------

def _read_run_info(data_dir: str) -> dict:
    """Read run_info.txt from data_dir and return a key→value dict."""
    path = os.path.join(data_dir, "run_info.txt")
    if not os.path.exists(path):
        return {}
    info = {}
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split(None, 1)
            if len(parts) == 2:
                info[parts[0]] = parts[1]
    return info


def _build_title(info: dict) -> str:
    """Build a human-readable figure title from the run_info dict."""
    if not info:
        return "Convergence of potential reconstruction"

    grid_labels = {
        "icosahedral":       "Icosahedral grid",
        "uniform":           r"Lat-lon grid (uniform $\theta$)",
        "uniform_cos_theta": r"Lat-lon grid (uniform $\cos\theta$)",
    }
    ic_labels = {
        "dipole":        "dipole",
        "tilted_dipole": "tilted dipole",
    }

    grid_str = grid_labels.get(info.get("grid_type", ""), info.get("grid_type", ""))
    ic_str   = ic_labels.get(info.get("initial_conditions", ""),
                              info.get("initial_conditions", ""))

    if "levels" in info:
        count_str = f"{info['levels']} levels"
    elif "steps" in info:
        count_str = f"{info['steps']} steps"
    else:
        count_str = ""

    parts = [p for p in [grid_str, count_str, (ic_str + " IC" if ic_str else "")] if p]
    return "Convergence — " + ", ".join(parts)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def parse_args():
    p = argparse.ArgumentParser(description="Plot convergence of potential reconstruction.")
    p.add_argument("data_dir", help="Directory containing reconstruction_n.csv / exact_n.csv pairs")
    p.add_argument("--save", default=None, metavar="FILE",
                   help="Save figure to FILE instead of showing it")
    return p.parse_args()


def main():
    apply_style()
    args = parse_args()

    info  = _read_run_info(args.data_dir)
    title = _build_title(info)

    fig, ax, results = plot_convergence(args.data_dir, title=title)

    print(f"{'level/tag':<12} {'N points':>10} {'L_inf':>12} {'L2':>12}")
    print("-" * 50)
    for r in results:
        print(f"{r['tag']:<12} {r['n']:>10} {r['l_inf']:>12.4e} {r['l2']:>12.4e}")

    if args.save:
        fig.savefig(args.save, **SAVEFIG_KW)
        print(f"\nSaved to {args.save}")
    else:
        plt.show()


if __name__ == "__main__":
    main()
