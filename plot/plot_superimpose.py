#!/usr/bin/env python3
"""
Superimpose convergence curves from multiple grid-type runs into a single
figure with two side-by-side axes (L∞ and L2).

Each sub-directory of BASE_DIR that contains a ``results/`` folder with
``reconstruction_*.csv`` / ``exact_*.csv`` pairs is treated as one series.
The series label is read from ``results/run_info.txt`` (grid_type field),
falling back to the sub-directory name.

A shared O(N^{-1/2}) reference line is drawn on both axes, anchored to the
first data point of the first series.

Usage
-----
  python plot/plot_superimpose.py data/convergence/dipole
  python plot/plot_superimpose.py data/convergence/dipole --save plots/super.png
"""
import argparse
import glob
import os
import sys

import numpy as np
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from plot.compare import convergence_data
from plot.metadata import read_run_info, GRID_LABELS_SHORT, BC_LABELS
from plot.style import apply_style, add_reference_slope, figsize, WIDTH_2COL
from plot.cli import add_save_arg, finish


def _series_label(info: dict, fallback: str) -> str:
    raw = info.get("grid_type", "")
    return GRID_LABELS_SHORT.get(raw, raw) or fallback


def _figure_title(base_dir: str, infos: list[dict]) -> str:
    # Use BC from the first run_info that has it
    bc_raw = next((i["boundary_conditions"] for i in infos
                   if i.get("boundary_conditions")), "")
    bc_str = BC_LABELS.get(bc_raw, bc_raw)
    return f"Convergence for {bc_str} potential" if bc_str else "Convergence"


def _collect_series(base_dir: str) -> list[dict]:
    """
    Walk *base_dir* for sub-directories that contain a ``results/`` folder
    with reconstruction CSV pairs.  Also accept a bare ``results/`` directly
    inside *base_dir* (single-series case).

    Returns a list of dicts:
        name     : sub-directory name (or '' for bare results)
        info     : dict from run_info.txt
        results  : list of dicts from convergence_data()
    """
    series = []

    # Case 1: base_dir itself is a results dir (has reconstruction_*.csv)
    if _has_csvs(base_dir):
        info = read_run_info(base_dir)
        results = convergence_data(base_dir)
        series.append({"name": os.path.basename(base_dir), "info": info, "results": results})
        return series

    # Case 2: look for <subdir>/results/
    entries = sorted(os.scandir(base_dir), key=lambda e: e.name)
    for entry in entries:
        if not entry.is_dir():
            continue
        results_dir = os.path.join(entry.path, "results")
        if _has_csvs(results_dir):
            info = read_run_info(results_dir)
            try:
                results = convergence_data(results_dir)
            except FileNotFoundError:
                continue
            series.append({"name": entry.name, "info": info, "results": results})

    return series


def _has_csvs(directory: str) -> bool:
    return bool(glob.glob(os.path.join(directory, "reconstruction_*.csv")))


# ---------------------------------------------------------------------------
# Plotting
# ---------------------------------------------------------------------------

def plot_superimposed(base_dir: str, save_path: str | None = None):
    colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]
    series_list = _collect_series(base_dir)
    if not series_list:
        print(f"No results found under '{base_dir}'", file=sys.stderr)
        sys.exit(1)

    fig, (ax_inf, ax_l2) = plt.subplots(1, 2, figsize=figsize(WIDTH_2COL, 0.42),
                                        sharey=False)

    ref_ns = ref_val = None  # anchor for the reference line

    for idx, series in enumerate(series_list):
        color = colors[idx % len(colors)]
        results = series["results"]
        label = _series_label(series["info"], series["name"])

        ns    = np.array([r["n"]     for r in results])
        linfs = np.array([r["l_inf"] for r in results])
        l2s   = np.array([r["l2"]   for r in results])

        ax_inf.loglog(ns, linfs, "o-", color=color, label=label, markersize=2.5)
        ax_l2.loglog( ns, l2s,   "s-", color=color, label=label, markersize=2.5)

        # Anchor reference line to the first point of the first series
        if ref_ns is None:
            ref_ns  = ns
            ref_val = linfs[0], l2s[0], ns[0]

    # Reference O(N^{-1/2}) line
    if ref_ns is not None:
        linf0, l2_0, _ = ref_val
        label = r"$O\!\left(N^{\boldsymbol{-}1/2}\right)$"
        add_reference_slope(ax_inf, ref_ns, linf0, -0.5, label=label,
                            linewidth=1.0)
        add_reference_slope(ax_l2, ref_ns, l2_0, -0.5, label=label,
                            linewidth=1.0)

    # Labels
    for ax, norm in [(ax_inf, r"$L_\infty$ error"), (ax_l2, r"$L_2$ error")]:
        ax.set_xlabel("grid points $N$")
        ax.set_ylabel("error")
        ax.set_title(norm)
        ax.grid(True, which="major", linewidth=0.4, alpha=0.3)
        ax.grid(True, which="minor", linewidth=0.3, alpha=0.15)

    # Single shared legend below the axes instead of a duplicated, oversized
    # box on each subplot.
    handles, labels = ax_inf.get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=len(labels),
               fontsize=7, frameon=False,
               bbox_to_anchor=(0.5, -0.06))

    infos = [s["info"] for s in series_list]
    fig.suptitle(_figure_title(base_dir, infos))
    fig.tight_layout(rect=(0, 0.06, 1, 1))

    finish(fig, save_path)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main():
    p = argparse.ArgumentParser(
        description="Superimpose convergence curves for multiple grid types."
    )
    p.add_argument("base_dir",
                   help="Directory containing sub-dirs with results/ folders "
                        "(e.g. data/convergence/dipole)")
    add_save_arg(p)
    args = p.parse_args()

    apply_style()
    plot_superimposed(args.base_dir, save_path=args.save)


if __name__ == "__main__":
    main()
