#!/usr/bin/env python3
"""Compare a solver shell stack against an exact shell stack.

Usage:
    python check_shells.py <solver_manifest> <exact_manifest>

Both arguments are the `*_shells.txt` manifests written by the `output` module.
Prints, per shell: relative L2 error of the potential and of the tangential
field, plus the raw RMS of the tangential field (which is the quantity that must
vanish on a PFSS source surface).

Columns of each shell CSV: x,y,z,area,potential,grad_r,grad_phi,grad_theta
When `b_field` is in the pipeline the last three hold B_r, B_phi, B_theta.
"""
import sys
import numpy as np


def load(manifest):
    base = manifest.rsplit("/", 1)[0]
    shells = []
    with open(manifest) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            k, r, path = line.split()
            try:
                d = np.loadtxt(path, delimiter=",", skiprows=1)
            except OSError:
                d = np.loadtxt(base + "/" + path.rsplit("/", 1)[-1],
                               delimiter=",", skiprows=1)
            shells.append((float(r), d))
    return shells


def rel_l2(a, b, w):
    num = np.sqrt(np.sum(w * (a - b) ** 2))
    den = np.sqrt(np.sum(w * b ** 2))
    return num / den if den > 0 else num


def main():
    got = load(sys.argv[1])
    ref = load(sys.argv[2])
    print(f"{'r':>10} {'psi rel L2':>12} {'Btan rel L2':>12} "
          f"{'rms |psi|':>12} {'rms |Btan|':>12} {'rms |Br|':>12}")
    print("  (rel L2 is meaningless where the reference itself is ~0, i.e. on "
          "the source surface;\n   read the rms columns there instead)")
    for (r, g), (r2, e) in zip(got, ref):
        assert abs(r - r2) < 1e-12, f"radius mismatch {r} vs {r2}"
        w = g[:, 3]
        psi_g, psi_e = g[:, 4], e[:, 4]
        # tangential = (grad_phi, grad_theta) columns 6,7
        tan_g = g[:, 6:8]
        tan_e = e[:, 6:8]
        btan = np.sqrt(np.sum(w[:, None] * tan_g ** 2) / np.sum(w))
        br = np.sqrt(np.sum(w * g[:, 5] ** 2) / np.sum(w))
        rpsi = np.sqrt(np.sum(w * psi_g ** 2) / np.sum(w))
        e_psi = rel_l2(psi_g, psi_e, w)
        e_tan = rel_l2(tan_g.ravel(), tan_e.ravel(),
                       np.repeat(w, 2))
        print(f"{r:10.6f} {e_psi:12.3e} {e_tan:12.3e} {rpsi:12.3e} "
              f"{btan:12.3e} {br:12.3e}")


if __name__ == "__main__":
    main()
