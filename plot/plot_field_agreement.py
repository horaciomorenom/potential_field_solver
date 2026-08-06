#!/usr/bin/env python3
"""
CLI entry point — how closely two solvers agree on B, and what that costs
downstream when the field lines are traced.

Reads ``field_agreement.csv`` (columns line_id,x,y,z,r,b_ref,b_new,angle_deg),
which holds both solvers' B at identical locations — written by
``pfsspy_cr2077.py --compare-field``. The optional trace pair adds the
downstream panel: how far apart the two integrations actually end up.

Four panels, one measure each:

  (a) direction difference against field strength — where the disagreement
      lives, which is the weak-field regions
  (b) |B| relative difference against radius — how it is distributed through
      the volume
  (c) cumulative distribution of the direction difference
  (d) per-line trace separation, if two field-line CSVs are given

Usage
-----
  python plot/plot_field_agreement.py outputs/pfsspy/field_agreement.csv
  python plot/plot_field_agreement.py outputs/pfsspy/field_agreement.csv \
      --traces outputs/solver/fieldlines_pfss_cr2077_grid.csv \
               outputs/pfsspy/fieldlines_pfsspy_cr2077_grid.csv \
      --save plots/field_agreement_pfsspy.pdf
"""
import argparse
import os
import sys

import numpy as np
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from plot.style import apply_style, figsize, WIDTH_2COL
from plot.cli import add_save_arg, finish

_PRIMARY = "#1f77b4"
_ACCENT = "#d62728"
_MUTED = "#7f7f7f"


def parse_args():
    p = argparse.ArgumentParser(
        description="Compare two solvers' magnetic field at shared points.")
    p.add_argument("csv", help="field_agreement.csv (both solvers' B)")
    p.add_argument("--traces", nargs=2, default=None,
                   metavar=("REF_CSV", "NEW_CSV"),
                   help="The two solvers' field-line CSVs; adds the per-line "
                        "trace-separation panel")
    p.add_argument("--labels", nargs=2, default=["solver", "pfsspy"],
                   metavar=("REF", "NEW"),
                   help="Names for the two solvers (default: solver pfsspy)")
    p.add_argument("--weak", type=float, default=0.1, metavar="B",
                   help="Field strength below which tracing is considered "
                        "ill-conditioned, in the CSV's units (default: 0.1)")
    add_save_arg(p)
    return p.parse_args()


def load_traces(path):
    """Return a list of (n, 3) point arrays, one per line_id."""
    d = np.genfromtxt(path, delimiter=",", names=True)
    ids = d["line_id"].astype(int)
    return [np.column_stack([d["x"][ids == i], d["y"][ids == i],
                             d["z"][ids == i]]) for i in np.unique(ids)]


def hausdorff(a, b):
    """Symmetric Hausdorff distance between two point sets.

    Brute force in chunks: the traces here are at most a few thousand points,
    and this keeps the plot package on numpy alone (no scipy), as documented
    in plot.md.
    """
    def one_way(p, q):
        worst = 0.0
        for lo in range(0, len(p), 512):
            block = p[lo:lo + 512]
            d = np.linalg.norm(block[:, None, :] - q[None, :, :], axis=2)
            worst = max(worst, d.min(axis=1).max())
        return worst
    return max(one_way(a, b), one_way(b, a))


def panel_angle_vs_strength(ax, b_ref, angle, weak, labels):
    """(a) The disagreement is a weak-field effect — show it directly."""
    ok = (b_ref > 0) & (angle > 0)
    hb = ax.hexbin(b_ref[ok], angle[ok], xscale="log", yscale="log",
                   gridsize=45, cmap="Blues", mincnt=1, linewidths=0)
    cb = ax.figure.colorbar(hb, ax=ax, pad=0.02)
    cb.set_label("samples per bin", fontsize=8)
    cb.ax.tick_params(labelsize=7)

    ax.axvline(weak, color=_ACCENT, linestyle="--", linewidth=0.9)
    ax.text(weak * 0.92, ax.get_ylim()[1], f"$|B| = {weak:g}$ G ",
            color=_ACCENT, fontsize=7, ha="right", va="top", rotation=90)

    med = np.median(angle[ok])
    ax.axhline(med, color=_MUTED, linewidth=0.8)
    ax.text(ax.get_xlim()[1], med, f" median {med:.2f}°", color=_MUTED,
            fontsize=7, ha="right", va="bottom")

    ax.set_xlabel(f"$|B|$, {labels[0]} (G)")
    ax.set_ylabel("direction difference (deg)")
    ax.set_title("(a) disagreement is a weak-field effect", loc="left")


def panel_magnitude_vs_radius(ax, r, b_ref, b_new, labels):
    """(b) Where in the volume the magnitudes differ."""
    rel = np.abs(b_new - b_ref) / np.maximum(b_ref, 1e-300)

    # Shell samples land on a handful of exact radii; binning those would
    # alias. Group on the radii themselves when there are few, and fall back
    # to bins for scattered samples (e.g. field-line trace points).
    shells = np.unique(r)
    if shells.size <= 64:
        mid = shells
        groups = [rel[r == v] for v in shells]
        marker = "o"
    else:
        edges = np.linspace(r.min(), r.max(), 40)
        mid = 0.5 * (edges[:-1] + edges[1:])
        idx = np.digitize(r, edges) - 1
        groups = [rel[idx == k] for k in range(len(mid))]
        marker = None

    q = np.array([np.percentile(g, [5, 50, 95]) if g.size else [np.nan] * 3
                  for g in groups])

    ax.fill_between(mid, q[:, 0], q[:, 2], color=_PRIMARY, alpha=0.20,
                    linewidth=0, label="5–95 %")
    ax.plot(mid, q[:, 1], color=_PRIMARY, marker=marker, markersize=3,
            label="median")
    ax.set_yscale("log")
    ax.set_xlabel("$r$ (solar radii)")
    ax.set_ylabel(r"$\left||B|_{\rm %s} - |B|_{\rm %s}\right| / |B|_{\rm %s}$"
                  % (labels[1], labels[0], labels[0]))
    ax.set_title("(b) magnitude difference through the volume", loc="left")
    ax.legend(loc="upper right")


def panel_angle_cdf(ax, angle, b_ref, weak, labels):
    """(c) The whole distribution, split by field strength."""
    for mask, color, style, name in (
            (b_ref >= weak, _PRIMARY, "-", f"$|B| \\geq {weak:g}$ G"),
            (b_ref < weak, _ACCENT, "--", f"$|B| < {weak:g}$ G")):
        a = np.sort(angle[mask])
        if a.size == 0:
            continue
        frac = np.arange(1, a.size + 1) / a.size
        ax.plot(np.maximum(a, 1e-4), 100 * frac, color=color, linestyle=style,
                label=f"{name}  ({100 * mask.mean():.0f} %)")

    for pct in (50, 95):
        ax.axhline(pct, color=_MUTED, linewidth=0.6, linestyle=":")
        # Axes coordinates in x so the label can't be clipped by the data range.
        ax.text(0.01, pct, f"{pct}th", color=_MUTED, fontsize=7, va="bottom",
                transform=ax.get_yaxis_transform())
    ax.set_xscale("log")
    ax.set_xlabel("direction difference (deg)")
    ax.set_ylabel("samples below (%)")
    ax.set_title("(c) cumulative direction difference", loc="left")
    # Both curves are saturated at 100 % on the right, so the middle-right of
    # the axes is the only region the legend can sit without covering data.
    ax.legend(loc="lower right")


def panel_trace_separation(ax, sep, labels):
    """(d) What the field agreement is worth once the lines are integrated."""
    bins = np.logspace(np.log10(max(sep.min(), 1e-4)),
                       np.log10(sep.max() * 1.2), 30)
    ax.hist(sep, bins=bins, color=_PRIMARY, alpha=0.85, linewidth=0)
    ax.set_xscale("log")

    # The tail is the whole point: name the lines that sit in it. The two are
    # close together on a log axis, so stagger the labels rather than letting
    # them collide.
    tail = np.argsort(sep)[-2:]
    top = ax.get_ylim()[1]
    for rank, i in enumerate(tail):
        ax.annotate(f"line {i}", xy=(sep[i], 0.5),
                    xytext=(sep[i], top * (0.18 + 0.14 * rank)),
                    color=_ACCENT, fontsize=7,
                    ha="right" if rank == 0 else "left",
                    arrowprops=dict(arrowstyle="-", color=_ACCENT,
                                    linewidth=0.7, shrinkB=0))
    med = np.median(sep)
    ax.axvline(med, color=_MUTED, linewidth=0.8)
    ax.text(med, ax.get_ylim()[1], f"median {med:.1e} ", color=_MUTED,
            fontsize=7, ha="right", va="top")

    ax.set_xlabel("trace separation (solar radii)")
    ax.set_ylabel("field lines")
    ax.set_title("(d) downstream: per-line trace separation", loc="left")


def main():
    args = parse_args()
    apply_style()

    print(f"Loading {args.csv} …")
    d = np.genfromtxt(args.csv, delimiter=",", names=True)
    b_ref, b_new = d["b_ref"], d["b_new"]
    angle, r = d["angle_deg"], d["r"]
    print(f"  {len(r)} sample points.")

    fig, axes = plt.subplots(2, 2, figsize=figsize(WIDTH_2COL, 0.78))
    panel_angle_vs_strength(axes[0, 0], b_ref, angle, args.weak, args.labels)
    panel_magnitude_vs_radius(axes[0, 1], r, b_ref, b_new, args.labels)
    panel_angle_cdf(axes[1, 0], angle, b_ref, args.weak, args.labels)

    if args.traces:
        print("Measuring trace separation …")
        A, B = (load_traces(p) for p in args.traces)
        sep = np.array([hausdorff(a, b) for a, b in zip(A, B)])
        panel_trace_separation(axes[1, 1], sep, args.labels)
        print(f"  {len(sep)} lines: median {np.median(sep):.2e}, "
              f"worst {sep.max():.3f} (line {int(np.argmax(sep))})")
    else:
        axes[1, 1].axis("off")

    fig.suptitle(f"Field agreement: {args.labels[1]} against "
                 f"{args.labels[0]}, {len(r)} shared sample points")
    finish(fig, args.save)


if __name__ == "__main__":
    main()
