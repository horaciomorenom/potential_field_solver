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
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from plot.compare import convergence_data
from plot.metadata import read_run_info, GRID_LABELS_SHORT, BC_LABELS
from plot.style import apply_style, figsize, WIDTH_2COL, add_reference_slope
from plot.cli import add_save_arg, finish


METRIC_LABEL = {"l_inf": r"$L_\infty$", "l2": r"$L_2$"}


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
        description="Plot convergence of the potential on the 3-D grid.")
    p.add_argument("data_dir",
                   help="Directory produced by run_convergence_3d.sh")
    p.add_argument("--field", default="potential",
                   choices=["potential", "grad_r", "grad_theta", "grad_phi",
                            "tangential"],
                   help="Field to measure (default: potential)")
    p.add_argument("--metric", default="l2", choices=["l2", "l_inf"],
                   help="Error norm to plot (default: l2)")
    add_save_arg(p)
    args = p.parse_args()

    apply_style()

    info = read_run_info(args.data_dir)
    grid = GRID_LABELS_SHORT.get(info.get("grid_type", ""), info.get("grid_type", ""))
    bc = BC_LABELS.get(info.get("boundary_conditions", ""),
                       info.get("boundary_conditions", ""))
    shells = collect(args.data_dir, field=args.field)
    metric = args.metric

    fig, (ax_n, ax_r) = plt.subplots(1, 2, figsize=figsize(WIDTH_2COL, 0.42))

    # ---- left panel: error vs surface resolution, one line per shell -------
    cmap = plt.get_cmap("viridis")
    n_shells = len(shells)
    for i, sh in enumerate(shells):
        ns = np.array([r["n"] for r in sh["results"]], dtype=float)
        err = np.array([r[metric] for r in sh["results"]], dtype=float)
        colour = cmap(i / max(1, n_shells - 1))
        ax_n.loglog(ns, err, "o-", color=colour, markersize=3.0,
                    label=rf"$r={sh['r']:.3g}$")

    # First-order guide anchored on the surface shell, the only one expected
    # to follow an algebraic rate.
    surf = shells[0]
    ns0 = np.array([r["n"] for r in surf["results"]], dtype=float)
    err0 = np.array([r[metric] for r in surf["results"]], dtype=float)
    if ns0.size:
        add_reference_slope(ax_n, ns0, err0[0], -0.5, label=r"$O(N^{-1/2})$")

    ax_n.set_xlabel("surface grid points $N$")
    ax_n.set_ylabel(f"{METRIC_LABEL[metric]} error in $\\Psi$")
    ax_n.set_title("Convergence per shell")
    ax_n.grid(True, which="both", linewidth=0.4, alpha=0.5)
    ax_n.legend(fontsize=5, ncol=2, framealpha=0.9)

    # ---- right panel: error vs radius at each resolution -------------------
    steps = sorted({r["tag"] for sh in shells for r in sh["results"]},
                   key=lambda t: int(t) if t.isdigit() else t)
    cmap2 = plt.get_cmap("plasma")
    for i, tag in enumerate(steps):
        rs, errs = [], []
        for sh in shells:
            hit = next((r for r in sh["results"] if r["tag"] == tag), None)
            if hit is not None:
                rs.append(sh["r"])
                errs.append(hit[metric])
        if not rs:
            continue
        n = next(r["n"] for sh in shells for r in sh["results"] if r["tag"] == tag)
        ax_r.semilogy(rs, errs, "o-", markersize=3.0,
                      color=cmap2(i / max(1, len(steps) - 1)),
                      label=rf"$N={n}$")

    ax_r.set_xlabel("shell radius $r$")
    ax_r.set_ylabel(f"{METRIC_LABEL[metric]} error in $\\Psi$")
    ax_r.set_title("Error vs radius")
    ax_r.grid(True, which="both", linewidth=0.4, alpha=0.5)
    ax_r.legend(fontsize=5, ncol=2, framealpha=0.9)

    bits = [b for b in (bc, grid) if b]
    fig.suptitle("3-D convergence of $\\Psi$"
                 + (f" — {', '.join(bits)}" if bits else ""))
    fig.tight_layout()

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
