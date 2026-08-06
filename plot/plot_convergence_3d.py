#!/usr/bin/env python3
"""
Plot convergence of the potential on the full 3-D (radial x surface) grid.

Reads a directory produced by ``run_convergence_3d.sh``:

  <data_dir>/shell_000/{reconstruction_<step>.csv, exact_<step>.csv, run_info.txt}
  <data_dir>/shell_001/...
  <data_dir>/radii.txt      # "<k> <r_k>" per shell
  <data_dir>/run_info.txt

Each shell directory is in exactly the layout ``convergence_data`` already
understands, so the per-shell error norms are computed with the existing
machinery and only the presentation is new.

Two panels:
  left   error vs surface resolution N, one line per shell
  right  error at the finest resolution vs shell radius r

The two regimes this is built to expose:
  * on the source surface (r = 1) the kernel is singular; with singularity
    subtraction the rate is O(h^2) on uniform and O(h^3) on gauss_legendre;
  * above the surface the kernel is smooth and the error collapses
    spectrally, improving further with increasing r.

Outer-shell floors are machine roundoff (~2e-17), not print artefacts -- the CSV
carries full max_digits10 precision. Both grids reach it; gauss_legendre needs
N ~ 800 where uniform needs N ~ 51200 (64x the points, ~4000x the work). Run the
ladder to step 11-12: truncated at N = 3200 the uniform far field looks like it
has a floor near 1e-13 when it is still converging.

Usage
-----
  python plot/plot_convergence_3d.py outputs/convergence_data_3d
  python plot/plot_convergence_3d.py outputs/convergence_data_3d --save plots/convergence_3d.png
  python plot/plot_convergence_3d.py outputs/convergence_data_3d --metric l_inf
"""
import argparse
import glob
import os
import sys

import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from plot.compare import convergence_data
from plot.metadata import (read_run_info, field_symbol, GRID_LABELS_SHORT,
                           BC_LABELS)
from plot.style import apply_style, figsize, WIDTH_2COL, add_reference_slope
from plot.cli import add_save_arg, finish


METRIC_LABEL = {"l_inf": r"$L_\infty$", "l2": r"$L_2$"}


def _roundoff_guide(ax, shells, metric):
    """Mark the double-precision floor when any curve has actually reached it.

    Several shells bottom out at ~1e-16 -- that is roundoff in the summation,
    not a solver error and not print quantisation (the CSVs carry full
    max_digits10 precision). Without the line a reader cannot tell a converged
    curve from a stalled one.
    """
    errs = [r[metric] for sh in shells for r in sh["results"] if r[metric] > 0]
    if not errs or min(errs) > 1e-14:
        return
    ax.axhline(2e-16, color="0.55", linestyle=":", linewidth=0.8, zorder=1)
    # Boxed: at this height the line runs through whichever curves have already
    # bottomed out, and an unboxed label lands on top of them.
    ax.annotate("double-precision roundoff", xy=(0.03, 2e-16),
                xycoords=("axes fraction", "data"), fontsize=5.5,
                color="0.35", va="top", zorder=6,
                bbox=dict(boxstyle="round,pad=0.15", facecolor="white",
                          edgecolor="none", alpha=0.75))


def read_radii(data_dir: str) -> dict[int, float]:
    """Map shell index -> radius from radii.txt, falling back to run_info."""
    path = os.path.join(data_dir, "radii.txt")
    radii: dict[int, float] = {}
    if os.path.exists(path):
        with open(path) as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                k, r = line.split()
                radii[int(k)] = float(r)
    return radii


def collect(data_dir: str, field: str = "potential") -> list[dict]:
    """Per-shell convergence results, sorted by shell index."""
    shell_dirs = sorted(glob.glob(os.path.join(data_dir, "shell_*")))
    if not shell_dirs:
        raise FileNotFoundError(
            f"No shell_* subdirectories found in '{data_dir}'. "
            "Run ./run_convergence_3d.sh first."
        )

    radii = read_radii(data_dir)
    shells = []
    for d in shell_dirs:
        k = int(os.path.basename(d).split("_")[1])
        r = radii.get(k, float(read_run_info(d).get("radius", "nan")))
        shells.append({"k": k, "r": r, "results": convergence_data(d, field=field)})
    return shells


def main():
    p = argparse.ArgumentParser(
        description="Plot convergence of a field on the 3-D grid.")
    p.add_argument("data_dir",
                   help="Directory produced by run_convergence_3d.sh")
    p.add_argument("--field", default="potential",
                   choices=["potential", "grad_r", "grad_theta", "grad_phi",
                            "tangential"],
                   help="Field to measure (default: potential)")
    p.add_argument("--metric", default="l2", choices=["l2", "l_inf"],
                   help="Error norm to plot (default: l2)")
    p.add_argument("--exclude-surface", action="store_true",
                   help="Drop the r = 1 shell. The surface is the singular "
                        "case and its behaviour differs qualitatively from "
                        "the smooth shells above it (for B_r it does not "
                        "converge at all -- it is exact at every resolution), "
                        "so plotting it alongside them compresses the scale "
                        "and mixes two stories")
    p.add_argument("--exclude-outer", action="store_true",
                   help="Drop the outermost shell. Under a source surface it "
                        "sits at r = R_ss, where psi and both tangential "
                        "components vanish identically (M_l(R_ss) = 0 term by "
                        "term) -- so for those fields it is flat on the "
                        "roundoff floor at every resolution and, like the "
                        "surface shell for B_r, only compresses the scale")
    add_save_arg(p)
    args = p.parse_args()

    apply_style()

    info = read_run_info(args.data_dir)
    grid = GRID_LABELS_SHORT.get(info.get("grid_type", ""), info.get("grid_type", ""))
    bc = BC_LABELS.get(info.get("boundary_conditions", ""),
                       info.get("boundary_conditions", ""))
    shells = collect(args.data_dir, field=args.field)
    if args.exclude_surface:
        shells = [sh for sh in shells if sh["r"] > 1.0 + 1e-9]
        if not shells:
            raise SystemExit("--exclude-surface left no shells to plot: this "
                             "run has only the r = 1 surface.")
    if args.exclude_outer:
        if len(shells) < 2:
            raise SystemExit("--exclude-outer would leave no shells to plot.")
        shells = shells[:-1]
    metric = args.metric
    sym = field_symbol(args.field)

    fig, (ax_n, ax_r) = plt.subplots(1, 2, figsize=figsize(WIDTH_2COL, 0.42))

    # ---- left panel: error vs surface resolution, one line per shell -------
    #
    # The surface shell is drawn in black rather than as the first step of the
    # ramp: it is the singular case (target on the source surface) and the only
    # one whose behaviour is qualitatively different, so it should not read as
    # merely "the innermost shell". The ramp then spans the smooth shells only.
    cmap = plt.get_cmap("viridis")
    off_surface = [sh for sh in shells if sh["r"] > 1.0 + 1e-9]
    for sh in shells:
        ns = np.array([r["n"] for r in sh["results"]], dtype=float)
        err = np.array([r[metric] for r in sh["results"]], dtype=float)
        if sh in off_surface:
            i = off_surface.index(sh)
            ax_n.loglog(ns, err, "o-", markersize=3.0,
                        color=cmap(i / max(1, len(off_surface) - 1)),
                        label=rf"$r={sh['r']:.3g}$")
        else:
            ax_n.loglog(ns, err, "s--", markersize=3.5, color="black",
                        linewidth=1.1, zorder=5,
                        label=rf"$r=1$ (surface)")

    # Second-order guide. h ~ N^(-1/2) on a quasi-uniform surface grid, so
    # O(h^2) is a slope of -1 in N. It is anchored on the outermost shell that
    # actually converges: the shells that are structurally exact (B_r at r = 1,
    # and psi/B_tan at r = R_ss) sit flat on the roundoff floor, and anchoring a
    # rate guide to one of those would imply a rate that does not exist.
    converging = [sh for sh in shells
                  if max(r[metric] for r in sh["results"]) > 1e-12]
    if converging:
        ref = converging[-1]
        ns0 = np.array([r["n"] for r in ref["results"]], dtype=float)
        err0 = np.array([r[metric] for r in ref["results"]], dtype=float)
        if ns0.size:
            add_reference_slope(ax_n, ns0, err0[0], -1.0, label=r"$O(h^2)$")

    _roundoff_guide(ax_n, shells, metric)

    ax_n.set_xlabel("surface grid points $N$")
    ax_n.set_ylabel(f"{METRIC_LABEL[metric]} error in {sym}")
    ax_n.set_title("Convergence per shell")
    ax_n.grid(True, which="both", linewidth=0.4, alpha=0.5)
    # The legend goes below the figure rather than inside the axes. An O(h^2)
    # family only spans a couple of decades over the resolution ladder, so the
    # curves occupy a wide diagonal band and every in-axes corner ends up
    # overlapping something -- "upper right" was clear only for the steeper
    # superalgebraic cases.

    # ---- right panel: error vs radius at each resolution -------------------
    # N is a magnitude, not an identity, and there are a dozen of them -- a
    # colourbar carries that far better than a twelve-entry legend printed on
    # top of the curves.
    steps = sorted({r["tag"] for sh in shells for r in sh["results"]},
                   key=lambda t: int(t) if t.isdigit() else t)
    cmap2 = plt.get_cmap("plasma")
    ns_all = [next(r["n"] for sh in shells for r in sh["results"]
                   if r["tag"] == tag) for tag in steps]
    norm = mpl.colors.LogNorm(vmin=min(ns_all), vmax=max(ns_all))
    for tag, n in zip(steps, ns_all):
        rs, errs = [], []
        for sh in shells:
            hit = next((r for r in sh["results"] if r["tag"] == tag), None)
            if hit is not None:
                rs.append(sh["r"])
                errs.append(hit[metric])
        if not rs:
            continue
        ax_r.semilogy(rs, errs, "o-", markersize=3.0, color=cmap2(norm(n)))

    cb = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cmap2), ax=ax_r,
                      pad=0.02)
    cb.set_label("surface grid points $N$")

    ax_r.set_xlabel("shell radius $r$")
    ax_r.set_ylabel(f"{METRIC_LABEL[metric]} error in {sym}")
    ax_r.set_title("Error vs radius")
    _roundoff_guide(ax_r, shells, metric)
    ax_r.grid(True, which="both", linewidth=0.4, alpha=0.5)

    bits = [b for b in (bc, grid) if b]
    if args.exclude_surface:
        bits.append("off-surface shells only")
    if args.exclude_outer:
        bits.append("outermost shell excluded")
    fig.suptitle(f"3-D convergence of {sym}"
                 + (f" — {', '.join(bits)}" if bits else ""))

    handles, labels = ax_n.get_legend_handles_labels()
    ncol = min(6, max(1, len(handles)))
    fig.legend(handles, labels, fontsize=6, ncol=ncol, frameon=False,
               loc="lower center", bbox_to_anchor=(0.5, 0.0))
    # Reserve the strip the legend occupies; one row per ncol-group of entries.
    nrows = int(np.ceil(len(handles) / ncol))
    fig.tight_layout(rect=(0.0, 0.03 + 0.035 * nrows, 1.0, 1.0))

    # ---- console table -----------------------------------------------------
    hdr_steps = [r["tag"] for r in shells[0]["results"]]
    ns_by_tag = {r["tag"]: r["n"] for r in shells[0]["results"]}
    print(f"\n{METRIC_LABEL[metric]} error in {args.field}"
          f"   (rows = shells, columns = surface resolution)\n")
    print(f"{'r':>8} " + " ".join(f"{('N=' + str(ns_by_tag[t])):>11}"
                                  for t in hdr_steps))
    print("-" * (9 + 12 * len(hdr_steps)))
    for sh in shells:
        by_tag = {r["tag"]: r[metric] for r in sh["results"]}
        row = " ".join(f"{by_tag.get(t, float('nan')):>11.3e}" for t in hdr_steps)
        print(f"{sh['r']:>8.4f} {row}")

    finish(fig, args.save)


if __name__ == "__main__":
    main()
