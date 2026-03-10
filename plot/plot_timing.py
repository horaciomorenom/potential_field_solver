#!/usr/bin/env python3
"""
Plot timing benchmark results from a directory of solver timing data.

Expected files in the directory:
  summary.csv    — one row per resolution level with mean/std timing
  run_info.txt   — simulation metadata written by the timing scripts

Usage
-----
  python plot/plot_timing.py data/timing/icosahedral/results/
  python plot/plot_timing.py data/timing/icosahedral/results/ --save timing.png
  python plot/plot_timing.py data/timing/icosahedral/results/ --modules potential
  python plot/plot_timing.py data/timing/icosahedral/results/ --modules potential icos_grid --save timing.png
"""
import argparse
import csv
import os
import sys

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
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
        return "Solver timing benchmark"

    grid_labels = {
        "icosahedral":       "Icosahedral grid",
        "uniform":           r"Lat-lon grid (uniform $\theta$)",
        "uniform_cos_theta": r"Lat-lon grid (uniform $\cos\theta$)",
    }
    ic_labels = {
        "dipole":        "dipole",
        "tilted_dipole": "tilted dipole",
    }

    integration_labels = {
        "direct_sum": "direct sum",
    }

    grid_str = grid_labels.get(info.get("grid_type", ""), info.get("grid_type", ""))
    ic_str = ic_labels.get(info.get("initial_conditions", ""),
                           info.get("initial_conditions", ""))
    integ_str = integration_labels.get(info.get("integration_method", ""),
                                       info.get("integration_method", ""))
    repeats = info.get("repeats", "?")

    parts = [p for p in [grid_str,
                         integ_str,
                         (ic_str + " IC" if ic_str else ""),
                         f"{repeats} repeats"] if p]
    return "Timing — " + ", ".join(parts)


# ---------------------------------------------------------------------------
# Data loading
# ---------------------------------------------------------------------------

def load_summary(data_dir: str):
    """Load summary.csv and return (header_list, rows_as_dicts)."""
    path = os.path.join(data_dir, "summary.csv")
    if not os.path.exists(path):
        print(f"Error: {path} not found.", file=sys.stderr)
        sys.exit(1)

    with open(path) as f:
        reader = csv.DictReader(f)
        rows = list(reader)

    return reader.fieldnames, rows


def _module_names(fieldnames):
    """Extract module names from summary.csv header.

    Columns are: level, n_points, mean_total_ms, std_total_ms,
                 mean_<mod>_ms, std_<mod>_ms, ...
    """
    modules = []
    for col in fieldnames:
        if col.startswith("mean_") and col.endswith("_ms") and col != "mean_total_ms":
            mod = col[len("mean_"):-len("_ms")]
            modules.append(mod)
    return modules


# ---------------------------------------------------------------------------
# Plotting
# ---------------------------------------------------------------------------

def _add_reference_slopes(ax, n_points, anchor_time):
    """Add O(N) and O(N^2) reference slopes anchored to the first data point."""
    n_ref = np.array([n_points[0], n_points[-1]])
    t_ref_n = anchor_time * (n_ref / n_ref[0])
    ax.plot(n_ref, t_ref_n, "k--", alpha=0.4, linewidth=1, label=r"$O(N)$")
    t_ref_n2 = anchor_time * (n_ref / n_ref[0]) ** 2
    ax.plot(n_ref, t_ref_n2, "k:", alpha=0.4, linewidth=1, label=r"$O(N^2)$")


def plot_timing(data_dir: str, title: str = None, filter_modules=None,
                integration_method: str = None):
    """Create timing plots and return (fig, axes, rows).

    Parameters
    ----------
    filter_modules : list[str] or None
        If given, plot only these modules (each gets its own log-log panel)
        instead of the default total + stacked-bar layout.
    """
    fieldnames, rows = load_summary(data_dir)
    all_modules = _module_names(fieldnames)

    n_points = np.array([int(r["n_points"]) for r in rows], dtype=float)
    mean_total = np.array([float(r["mean_total_ms"]) for r in rows])
    std_total = np.array([float(r["std_total_ms"]) for r in rows])

    # Module breakdown arrays
    mod_means = {}
    mod_stds = {}
    for mod in all_modules:
        mod_means[mod] = np.array([float(r[f"mean_{mod}_ms"]) for r in rows])
        mod_stds[mod] = np.array([float(r[f"std_{mod}_ms"]) for r in rows])

    # ----- Filtered module view: one log-log panel per module -----
    if filter_modules:
        n_panels = len(filter_modules)
        fig, axes = plt.subplots(1, n_panels,
                                 figsize=(7 * n_panels, 6), squeeze=False)
        axes = axes[0]
        colors = plt.cm.tab10(np.linspace(0, 1, max(n_panels, 1)))

        for i, mod in enumerate(filter_modules):
            ax = axes[i]
            ax.errorbar(n_points, mod_means[mod], yerr=mod_stds[mod],
                        fmt="o-", capsize=4, linewidth=2, markersize=7,
                        color=colors[i], label=mod)
            _add_reference_slopes(ax, n_points, mod_means[mod][0])
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_xlabel("Number of grid points (N)")
            ax.set_ylabel("Time (ms)")
            ax.set_title(mod)
            ax.legend()
            ax.grid(True, which="both", alpha=0.3)

        if title:
            fig.suptitle(title)
        fig.tight_layout()
        return fig, axes, rows

    # ----- Default view: total time + stacked bar breakdown -----
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    # --- Left panel: total runtime (log-log) with reference slopes ---
    ax = axes[0]
    ax.errorbar(n_points, mean_total, yerr=std_total,
                fmt="o-", capsize=4, linewidth=2, markersize=7,
                color="tab:blue", label="Total time")
    _add_reference_slopes(ax, n_points, mean_total[0])

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Number of grid points (N)")
    ax.set_ylabel("Time (ms)")
    panel_title = "Total pipeline time"
    if integration_method:
        panel_title += f" ({integration_method})"
    ax.set_title(panel_title)
    ax.legend()
    ax.grid(True, which="both", alpha=0.3)

    # --- Right panel: module breakdown (stacked bar) ---
    ax = axes[1]
    x = np.arange(len(n_points))
    bar_width = 0.6
    bottom = np.zeros(len(n_points))
    colors = plt.cm.tab10(np.linspace(0, 1, max(len(all_modules), 1)))

    for i, mod in enumerate(all_modules):
        ax.bar(x, mod_means[mod], bar_width, bottom=bottom,
               label=mod, color=colors[i])
        bottom += mod_means[mod]

    ax.set_xticks(x)
    ax.set_xticklabels([f"{int(n)}" for n in n_points], rotation=45, ha="right")
    ax.set_xlabel("Number of grid points (N)")
    ax.set_ylabel("Time (ms)")
    ax.set_title("Module breakdown")
    ax.legend(loc="upper left", fontsize="small")
    ax.grid(True, axis="y", alpha=0.3)

    if title:
        fig.suptitle(title)

    fig.tight_layout()
    return fig, axes, rows


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def parse_args():
    p = argparse.ArgumentParser(description="Plot timing benchmark results.")
    p.add_argument("data_dir",
                   help="Directory containing summary.csv and run_info.txt")
    p.add_argument("--save", default=None, metavar="FILE",
                   help="Save figure to FILE instead of showing it")
    p.add_argument("--modules", nargs="+", default=None, metavar="MOD",
                   help="Plot only these modules (e.g. --modules potential icos_grid)")
    return p.parse_args()


def main():
    apply_style()
    args = parse_args()

    info = _read_run_info(args.data_dir)
    title = _build_title(info)
    fieldnames, rows = load_summary(args.data_dir)
    all_modules = _module_names(fieldnames)

    # Validate --modules against what's in the CSV
    filter_modules = args.modules
    if filter_modules:
        unknown = [m for m in filter_modules if m not in all_modules]
        if unknown:
            print(f"Error: unknown module(s): {', '.join(unknown)}", file=sys.stderr)
            print(f"Available: {', '.join(all_modules)}", file=sys.stderr)
            sys.exit(1)

    # Print summary table (show filtered modules only, or all)
    show_modules = filter_modules or all_modules
    mod_header = "".join(f"  {m:>12}" for m in show_modules)
    print(f"{'level':<8} {'N points':>10} {'mean_ms':>10} {'std_ms':>10}{mod_header}")
    print("-" * (40 + 14 * len(show_modules)))

    for r in rows:
        mod_vals = "".join(f"  {float(r[f'mean_{m}_ms']):>12.3f}" for m in show_modules)
        print(f"{r['level']:<8} {r['n_points']:>10} "
              f"{float(r['mean_total_ms']):>10.3f} "
              f"{float(r['std_total_ms']):>10.3f}{mod_vals}")

    fig, axes, _ = plot_timing(args.data_dir, title=title,
                               filter_modules=filter_modules)

    if args.save:
        os.makedirs(os.path.dirname(args.save) or ".", exist_ok=True)
        fig.savefig(args.save, **SAVEFIG_KW)
        print(f"\nSaved to {args.save}")
    else:
        plt.show()


if __name__ == "__main__":
    main()
