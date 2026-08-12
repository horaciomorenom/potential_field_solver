#!/usr/bin/env python3
"""
Plot thread-scaling benchmark results produced by time_parallel_ico.sh.

Expected layout in the directory:
  run_info.txt              — top-level metadata (thread_list, levels, ...)
  threads_<n>/summary.csv   — mean/std timing per level for n threads
  threads_<n>/run_info.txt  — metadata for that thread count

Two panels are produced:
  left  — speedup    T(1) / T(p)   vs thread count, one curve per level
  right — efficiency speedup / p   vs thread count, one curve per level

Usage
-----
  python plot/plot_scaling.py data/timing/parallel/results/
  python plot/plot_scaling.py data/timing/parallel/results/ --save scaling.png
  python plot/plot_scaling.py data/timing/parallel/results/ --metric potential
"""
import argparse
import csv
import glob
import os
import re
import sys

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from metadata import read_run_info, build_title
from style import apply_style, save_figure, WIDTH_2COL


# ---------------------------------------------------------------------------
# Data loading
# ---------------------------------------------------------------------------

def load_thread_dirs(data_dir: str):
    """Return a sorted list of (n_threads, summary_rows) for each threads_<n>/ dir."""
    out = []
    for path in glob.glob(os.path.join(data_dir, "threads_*")):
        if not os.path.isdir(path):
            continue
        m = re.search(r"threads_(\d+)$", os.path.basename(path))
        if not m:
            continue
        n_threads = int(m.group(1))
        summary = os.path.join(path, "summary.csv")
        if not os.path.exists(summary):
            print(f"Warning: {summary} missing, skipping.", file=sys.stderr)
            continue
        with open(summary) as f:
            rows = list(csv.DictReader(f))
        out.append((n_threads, rows))

    if not out:
        print(f"Error: no threads_<n>/summary.csv found under {data_dir}", file=sys.stderr)
        sys.exit(1)

    out.sort(key=lambda t: t[0])
    return out


def build_timing_table(thread_data, metric: str):
    """Build {level: {n_threads: time_ms}} and an ordered level list.

    *metric* is "total" or a module name; the column read is mean_<metric>_ms.
    """
    col = f"mean_{metric}_ms"
    table: dict[str, dict[int, float]] = {}
    npts: dict[str, int] = {}

    for n_threads, rows in thread_data:
        for r in rows:
            if col not in r:
                print(f"Error: column '{col}' not in summary.csv. "
                      f"Available metrics come from mean_*_ms columns.", file=sys.stderr)
                sys.exit(1)
            lvl = r["level"]
            table.setdefault(lvl, {})[n_threads] = float(r[col])
            npts[lvl] = int(r["n_points"])

    levels = sorted(table.keys(), key=int)
    return table, npts, levels


# ---------------------------------------------------------------------------
# Plotting
# ---------------------------------------------------------------------------

def plot_scaling(data_dir: str, metric: str = "total", title: str = None):
    thread_data = load_thread_dirs(data_dir)
    threads = [t for t, _ in thread_data]
    table, npts, levels = build_timing_table(thread_data, metric)

    if 1 not in threads:
        print("Warning: no serial (threads_1) baseline found; "
              "speedup is normalised to the smallest thread count instead.",
              file=sys.stderr)
    baseline = min(threads)

    fig, axes = plt.subplots(1, 2, figsize=(WIDTH_2COL, WIDTH_2COL * 0.42))
    colors = plt.cm.viridis(np.linspace(0, 0.9, max(len(levels), 1)))

    ideal = np.array(threads, dtype=float)

    for i, lvl in enumerate(levels):
        times = table[lvl]
        # Restrict to thread counts actually measured for this level
        p = np.array([t for t in threads if t in times], dtype=float)
        t_p = np.array([times[t] for t in p])
        t_base = times.get(baseline)
        if t_base is None:
            continue
        speedup = t_base / t_p
        efficiency = speedup / (p / baseline)

        label = f"level {lvl} (N={npts[lvl]})"
        axes[0].plot(p, speedup, "o-", color=colors[i], label=label)
        axes[1].plot(p, efficiency, "o-", color=colors[i], label=label)

    # Left: speedup
    ax = axes[0]
    ax.plot(ideal, ideal / baseline, "k--", alpha=0.5, linewidth=1, label="ideal")
    ax.set_xlabel("Threads")
    ax.set_ylabel(f"Speedup  T({baseline}) / T(p)")
    ax.set_title(f"Strong scaling — {metric}")
    ax.set_xscale("log", base=2)
    ax.set_yscale("log", base=2)
    ax.set_xticks(threads)
    ax.get_xaxis().set_major_formatter(plt.ScalarFormatter())
    ax.legend(fontsize="small")
    ax.grid(True, which="both", alpha=0.3)

    # Right: parallel efficiency
    ax = axes[1]
    ax.axhline(1.0, color="k", linestyle="--", alpha=0.5, linewidth=1, label="ideal")
    ax.set_xlabel("Threads")
    ax.set_ylabel("Parallel efficiency")
    ax.set_title(f"Parallel efficiency — {metric}")
    ax.set_xscale("log", base=2)
    ax.set_xticks(threads)
    ax.get_xaxis().set_major_formatter(plt.ScalarFormatter())
    ax.set_ylim(0, 1.15)
    ax.legend(fontsize="small")
    ax.grid(True, which="both", alpha=0.3)

    if title:
        fig.suptitle(title)
    fig.tight_layout()
    return fig, axes


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def parse_args():
    p = argparse.ArgumentParser(description="Plot thread-scaling benchmark results.")
    p.add_argument("data_dir",
                   help="Directory containing threads_<n>/ subdirectories")
    p.add_argument("--metric", default="total", metavar="NAME",
                   help="Metric to plot: 'total' (default) or a module name "
                        "(e.g. potential)")
    p.add_argument("--save", default=None, metavar="FILE",
                   help="Save figure to FILE instead of showing it")
    return p.parse_args()


def main():
    apply_style()
    args = parse_args()

    info = read_run_info(args.data_dir)
    title = build_title(info, "Thread scaling", show_repeats=True,
                        show_integration=True)

    fig, _ = plot_scaling(args.data_dir, metric=args.metric, title=title)

    if args.save:
        os.makedirs(os.path.dirname(args.save) or ".", exist_ok=True)
        out = save_figure(fig, args.save)
        print(f"Saved to {out}")
    else:
        plt.show()


if __name__ == "__main__":
    main()
