#!/usr/bin/env python3
"""
PFSS reference run with pfsspy — CR2077, for comparison against this solver.

Recreates the run specified in ``notes/pfss_cr2077_run.md`` using pfsspy's
finite-difference PFSS solver instead of the boundary-integral kernel in
``src/``, and writes its field lines in the *same* CSV format the
``fieldline_trace`` module emits, so ``plot/plot_fieldlines.py`` and
``plot/compare.py`` can be pointed straight at them.

What is held fixed against the notes
------------------------------------
* Boundary data: ``initial_data/cr2077.gz``, NaN→0, area-weighted monopole
  removed. The GONG map is CEA (uniform in sin-latitude), which is exactly
  pfsspy's own grid, so the 360 × 180 pixels are used natively — no
  interpolation, and the §3 diagnostics reproduce to 6 decimals.
* Model: ∇²ψ = 0 on 1 ≤ r ≤ 2.5, B_r prescribed at r = 1, B_θ = B_φ = 0 at
  R_ss.
* Tracing: the notes' RK4 is reimplemented here rather than using pfsspy's
  tracer, so the integrator, step size, seed radius, footpoint radius, escape
  radius, step budget and null threshold are all identical (§4). The only
  thing that differs between the two runs is how B is computed — which is the
  point of the comparison.

What necessarily differs
------------------------
pfsspy solves on a volumetric mesh, uniform in (φ, sin θ, log r), and the
tracer interpolates B trilinearly from it. This solver evaluates B directly
from the differentiated kernel at arbitrary points. So the pfsspy traces carry
a radial-resolution (``--nrho``) and an interpolation error that the reference
run does not — see §6 of the notes.

Agreement, as run
-----------------
* Uniform 12 × 16: 125 closed / 67 open, identical to the notes, and
  line-for-line — all 192 statuses agree at ``--nrho 120``. At ``--nrho 60``
  one line near the open/closed boundary fails to close, so the radial mesh,
  not the horizontal one, is what limits this.
* Flux, 200: 184 closed / 16 open, also identical, but only once the step
  budget is raised (``--max-steps 60000``). With the notes' 10000 steps six of
  the open lines are still short of R_ss and come back ``truncated``.

* Mixed (uniform 12 × 16 then flux, 200): 392 lines, and each half reproduces
  its own counts above — the two seedings do not interact, the point of
  tracing them together is the picture. Needs ``--max-steps 60000`` for the
  same reason the flux run does.

Usage
-----
  python pfsspy_cr2077.py                      # both seedings, default nrho
  python pfsspy_cr2077.py --seed-mode grid     # just the 12 × 16 figure
  python pfsspy_cr2077.py --seed-mode mixed --max-steps 60000   # both at once
  python pfsspy_cr2077.py --nrho 120           # radial-convergence check

then, to look at the result the same way as the reference figures:

  python plot/plot_fieldlines.py outputs/pfsspy/fieldlines_pfsspy_cr2077_grid.csv \
         --surface outputs/pfsspy/results_pfsspy_cr2077_surface.csv
"""
import argparse
import os
import sys
import time
import warnings

import numpy as np

REPO = os.path.dirname(os.path.abspath(__file__))

# Reference values from notes/pfss_cr2077_run.md §3, for the printed check.
REF = {"max_br": 44.734538, "unsigned_flux": 18.656892,
       "grid": (125, 67), "flux": (184, 16)}


def parse_args():
    p = argparse.ArgumentParser(
        description="pfsspy PFSS run on CR2077, matched to "
                    "notes/pfss_cr2077_run.md.")
    p.add_argument("--magnetogram",
                   default=os.path.join(REPO, "initial_data/cr2077.gz"),
                   help="GONG synoptic FITS (default: CR2077)")
    p.add_argument("--rss", type=float, default=2.5,
                   help="Source-surface radius (default: 2.5)")
    p.add_argument("--nrho", type=int, default=120,
                   help="Radial cells in pfsspy's log-r mesh (default: 120). "
                        "The notes' solver has no radial mesh, so this has no "
                        "counterpart there; vary it to size the error it adds.")
    p.add_argument("--seed-mode", default="both",
                   choices=["grid", "flux", "mixed", "both"],
                   help="Seeding: uniform 12 × 16 (the figure worth comparing), "
                        "the 200 strongest |B_r|·A points, 'mixed' for both "
                        "seed sets in one trace (uniform coverage plus dense "
                        "sampling over the active regions), or 'both' for the "
                        "two separate traces (default)")
    p.add_argument("--n-theta", type=int, default=12,
                   help="Colatitude seeds for --seed-mode grid (default: 12)")
    p.add_argument("--n-phi", type=int, default=16,
                   help="Longitude seeds for --seed-mode grid (default: 16)")
    p.add_argument("--n-seeds", type=int, default=200,
                   help="Seeds for --seed-mode flux (default: 200)")
    p.add_argument("--max-steps", type=int, default=10000,
                   help="RK4 step budget per direction (default: 10000)")
    p.add_argument("--compare-field", metavar="CSV", default=None,
                   help="Solver field-line CSV. Samples pfsspy's B at every "
                        "point of it and writes field_agreement.csv (B from "
                        "both solvers at the same locations) instead of "
                        "tracing. Feed that to plot/plot_field_agreement.py.")
    p.add_argument("--compare-shells", metavar="MANIFEST", default=None,
                   help="Solver shell manifest (<stem>_shells.txt from a "
                        "radial_grid_type log run). Samples pfsspy's B at "
                        "every shell node and writes field_agreement.csv. "
                        "Radii coincide exactly when the run used "
                        "r_max = R_ss and (n_radial-1) divides --nrho.")
    p.add_argument("--stride", type=int, default=4, metavar="K",
                   help="Write every Kth surface point per shell to the "
                        "comparison table (default: 4). Statistics are always "
                        "computed on every point; this only thins the file "
                        "the plot script has to read.")
    p.add_argument("--outdir", default=os.path.join(REPO, "outputs/pfsspy"),
                   help="Output directory (default: outputs/pfsspy)")
    p.add_argument("--no-remove-monopole", action="store_true",
                   help="Keep the map's net signed flux (the notes remove it)")
    return p.parse_args()


# --------------------------------------------------------------------------
# Boundary data
# --------------------------------------------------------------------------

def load_boundary(path, remove_monopole=True):
    """Load the CEA synoptic map as pfsspy wants it, on its native grid.

    Returns ``(map, diagnostics)``. The map data is (n_theta, n_phi) with row
    0 at sin(lat) = −1, which is both the FITS row order and pfsspy's.
    """
    import sunpy.map

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = sunpy.map.Map(path)

    br = np.nan_to_num(np.asarray(m.data, dtype=float), nan=0.0,
                       posinf=0.0, neginf=0.0)

    # CEA pixels are all the same area, so the area-weighted mean is the mean.
    n_theta, n_phi = br.shape
    area = (2.0 / n_theta) * (2.0 * np.pi / n_phi)
    if remove_monopole:
        br = br - br.mean()

    meta = m.meta.copy()
    meta["bunit"] = "G"  # 'GAUSS' is not a parseable FITS unit
    m = sunpy.map.Map(br, meta)

    diag = {"n_theta": n_theta, "n_phi": n_phi, "area": area,
            "max_br": np.abs(br).max(),
            "unsigned_flux": np.abs(br).sum() * area,
            "signed_flux": br.sum() * area}
    return m, diag


def grid_geometry(n_theta, n_phi):
    """Cell-centre (θ, φ) of the native grid, in the notes' §3 ordering.

    Colatitude runs north-to-south (``cos θ_i = 1 − (i+½)Δμ``), i.e. the
    reverse of the FITS rows, which is the order the solver's surface CSV uses.
    """
    dmu = 2.0 / n_theta
    dphi = 2.0 * np.pi / n_phi
    cos_theta = 1.0 - (np.arange(n_theta) + 0.5) * dmu
    phi = (np.arange(n_phi) + 0.5) * dphi
    return cos_theta, phi


# --------------------------------------------------------------------------
# Field evaluation
# --------------------------------------------------------------------------

class PfsspyField:
    """Cartesian B(x) from a solved pfsspy output.

    Wraps the trilinear interpolator pfsspy builds over its (φ, sin θ, log r)
    mesh. Points are clamped to the mesh: an RK4 stage can overshoot the
    source surface or dip below r = 1 before the termination test sees it, and
    a clamp there is harmless because the step that did it is about to end the
    line anyway.
    """

    def __init__(self, output):
        self._interp = output._brgi          # built once, cached on output
        self._rho_max = np.log(output.grid.rss) + 0.01   # pfsspy's ghost layer
        self.unit = output.bunit

    def __call__(self, pos):
        """``pos`` is (n, 3) Cartesian in solar radii; returns (n, 3) B."""
        x, y, z = pos[:, 0], pos[:, 1], pos[:, 2]
        r = np.sqrt(x * x + y * y + z * z)
        s = np.clip(z / np.maximum(r, 1e-300), -1.0, 1.0)
        phi = np.mod(np.arctan2(y, x), 2.0 * np.pi)
        rho = np.clip(np.log(np.maximum(r, 1.0)), 0.0, self._rho_max)
        return np.asarray(self._interp(np.column_stack([phi, s, rho])),
                          dtype=float)


# --------------------------------------------------------------------------
# Tracing — RK4 exactly as specified in §4 of the notes
# --------------------------------------------------------------------------

def _unit(b):
    n = np.linalg.norm(b, axis=1, keepdims=True)
    return b / np.maximum(n, 1e-300)


def _trace_direction(field, seeds, sign, ds, r_end, r_escape, max_steps,
                     b_floor):
    """Trace every seed one way. Returns per-seed (points, statuses).

    ``points`` is (n_i, 6): x, y, z, bx, by, bz including the seed itself.
    Field evaluation is batched over the still-live lines, so the cost is one
    interpolator call per RK4 stage rather than one per line.
    """
    n = len(seeds)
    pos = np.array(seeds, dtype=float)
    alive = np.ones(n, dtype=bool)
    tracks = [[] for _ in range(n)]
    status = ["truncated"] * n

    b = field(pos)
    for i in range(n):
        tracks[i].append((*pos[i], *b[i]))

    for _ in range(max_steps):
        idx = np.flatnonzero(alive)
        if idx.size == 0:
            break

        p = pos[idx]
        k1 = field(p)
        null = np.linalg.norm(k1, axis=1) < b_floor
        if null.any():
            for i in idx[null]:
                status[i] = "null"
            alive[idx[null]] = False
            keep = ~null
            idx, p, k1 = idx[keep], p[keep], k1[keep]
            if idx.size == 0:
                break

        h = sign * ds
        k1 = _unit(k1)
        k2 = _unit(field(p + 0.5 * h * k1))
        k3 = _unit(field(p + 0.5 * h * k2))
        k4 = _unit(field(p + h * k3))
        p = p + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)

        b = field(p)
        pos[idx] = p
        for k, i in enumerate(idx):
            tracks[i].append((*p[k], *b[k]))

        r = np.linalg.norm(p, axis=1)
        # Order matters only for a line that somehow satisfies both; the
        # escape test runs after the step, so open lines end just past R_ss.
        for i in idx[r < r_end]:
            status[i] = "footpoint"
        for i in idx[r > r_escape]:
            status[i] = "escape"
        alive[idx[(r < r_end) | (r > r_escape)]] = False

    return [np.array(t) for t in tracks], status


def trace(field, seeds, ds, r_end, r_escape, max_steps, b_floor):
    """Trace both directions from each seed and concatenate at s = 0."""
    fwd, fwd_status = _trace_direction(field, seeds, +1.0, ds, r_end, r_escape,
                                       max_steps, b_floor)
    bwd, bwd_status = _trace_direction(field, seeds, -1.0, ds, r_end, r_escape,
                                       max_steps, b_floor)

    lines, statuses = [], []
    for f, b, sf, sb in zip(fwd, bwd, fwd_status, bwd_status):
        # Backward leg reversed, seed point dropped (it opens the forward leg).
        pts = np.vstack([b[:0:-1], f])
        s = ds * np.arange(-(len(b) - 1), len(f))
        lines.append(np.column_stack([s, pts]))

        if "escape" in (sf, sb):
            statuses.append("open")
        elif sf == "footpoint" and sb == "footpoint":
            statuses.append("closed")
        elif "null" in (sf, sb):
            statuses.append("null")
        else:
            statuses.append("truncated")
    return lines, statuses


# --------------------------------------------------------------------------
# Seeding — §4 of the notes
# --------------------------------------------------------------------------

def _to_cart(r, cos_theta, phi):
    sin_theta = np.sqrt(np.maximum(1.0 - cos_theta**2, 0.0))
    return np.column_stack([r * sin_theta * np.cos(phi),
                            r * sin_theta * np.sin(phi),
                            r * cos_theta])


def seeds_grid(r_seed, n_theta, n_phi):
    """θ_i = π(i+½)/n_θ, φ_k = 2πk/n_φ — cell-centred in θ only."""
    theta = np.pi * (np.arange(n_theta) + 0.5) / n_theta
    phi = 2.0 * np.pi * np.arange(n_phi) / n_phi
    th, ph = np.meshgrid(theta, phi, indexing="ij")
    return _to_cart(r_seed, np.cos(th).ravel(), ph.ravel())


def seeds_flux(r_seed, br, n_seeds):
    """The ``n_seeds`` surface points with the largest |B_r|·A.

    Areas are equal on this grid, so this is the largest |B_r|. Seeds are
    emitted in descending |B_r|, which reproduces the solver's seed ordering
    point-for-point, so line ids line up between the two runs.
    """
    n_theta, n_phi = br.shape
    cos_theta, phi = grid_geometry(n_theta, n_phi)
    # FITS rows are south-to-north; flip to the grid's north-to-south order.
    br_grid = br[::-1, :]
    idx = np.argsort(np.abs(br_grid).ravel(), kind="stable")[::-1][:n_seeds]
    i, j = np.unravel_index(idx, (n_theta, n_phi))
    return _to_cart(r_seed, cos_theta[i], phi[j])


# --------------------------------------------------------------------------
# Output — the fieldline_trace module's format
# --------------------------------------------------------------------------

def write_lines(path, lines, statuses, seeds):
    with open(path, "w") as f:
        f.write("line_id,s,x,y,z,bx,by,bz\n")
        for i, line in enumerate(lines):
            for row in line:
                f.write("%d,%s\n" % (i, ",".join(f"{v:.17e}" for v in row)))

    stem, _ = os.path.splitext(path)
    with open(stem + "_lines.txt", "w") as f:
        f.write("# line_id  status  n_points  seed_x  seed_y  seed_z\n")
        for i, (line, status, seed) in enumerate(zip(lines, statuses, seeds)):
            f.write("%d %s %d %s\n" % (i, status, len(line),
                                       " ".join(f"{v:.17e}" for v in seed)))


def write_field_agreement(path, field, reference_csv):
    """Sample ``field`` at every point of a solver field-line CSV.

    The solver carries its own B along each traced line, so its trace points
    double as a sample of the volume — one that is dense exactly where the
    comparison matters. Writing both solvers' B at identical locations turns
    "do the two fields agree?" into a question about numbers rather than about
    two pictures of field lines.
    """
    d = np.genfromtxt(reference_csv, delimiter=",", names=True)
    pos = np.column_stack([d["x"], d["y"], d["z"]])
    b_ref = np.column_stack([d["bx"], d["by"], d["bz"]])
    b_new = field(pos)

    n_ref = np.linalg.norm(b_ref, axis=1)
    n_new = np.linalg.norm(b_new, axis=1)
    cos = np.sum(b_ref * b_new, axis=1) / np.maximum(n_ref * n_new, 1e-300)
    angle = np.degrees(np.arccos(np.clip(cos, -1.0, 1.0)))
    r = np.linalg.norm(pos, axis=1)

    with open(path, "w") as f:
        f.write("line_id,x,y,z,r,b_ref,b_new,angle_deg\n")
        for i, row in enumerate(zip(d["line_id"].astype(int), pos[:, 0],
                                    pos[:, 1], pos[:, 2], r, n_ref, n_new,
                                    angle)):
            f.write("%d,%s\n" % (row[0],
                                 ",".join(f"{v:.17e}" for v in row[1:])))
    return len(r), np.median(np.abs(n_new - n_ref) / n_ref), np.median(angle)


def _spherical_to_cartesian(pos, b_r, b_theta, b_phi):
    """Rebuild the Cartesian B the solver's shell CSVs store in components.

    Same basis and pole convention as the solver's b_field module: at
    sin(theta) = 0 the azimuth is undefined and phi = 0 is the choice.
    """
    r = np.linalg.norm(pos, axis=1)
    e_r = pos / r[:, None]
    cos_t = e_r[:, 2]
    sin_t = np.sqrt(np.maximum(0.0, 1.0 - cos_t**2))
    pole = sin_t <= 0.0
    cos_p = np.where(pole, 1.0, e_r[:, 0] / np.where(pole, 1.0, sin_t))
    sin_p = np.where(pole, 0.0, e_r[:, 1] / np.where(pole, 1.0, sin_t))

    e_t = np.column_stack([cos_t * cos_p, cos_t * sin_p, -sin_t])
    e_p = np.column_stack([-sin_p, cos_p, np.zeros_like(sin_p)])
    return (b_r[:, None] * e_r + b_theta[:, None] * e_t
            + b_phi[:, None] * e_p), r


def write_shell_agreement(path, field, manifest, stride, rss, nrho):
    """Sample ``field`` at every node of the solver's log-r shell grid.

    This is the interpolation-free comparison: the solver evaluates B at these
    points from its kernel, and when the shell radii sit on pfsspy's own
    radial nodes the trilinear interpolation below degenerates to a purely
    horizontal one — no radial error at all. Which radii actually coincide is
    checked and reported rather than assumed.
    """
    rows = [ln.split() for ln in open(manifest) if not ln.startswith("#")]
    shells = [(int(k), float(r), p) for k, r, p in rows]

    # pfsspy's radial nodes, for the coincidence check.
    rho_nodes = np.linspace(0.0, np.log(rss), nrho + 1)
    on_node = [abs(np.log(r) - rho_nodes).min() < 1e-12 for _, r, _ in shells]

    stats = {"rel": [], "ang": [], "n": 0}
    with open(path, "w") as f:
        f.write("shell,x,y,z,r,b_ref,b_new,angle_deg\n")
        for (k, r_k, csv_path), exact in zip(shells, on_node):
            d = np.loadtxt(csv_path, delimiter=",", skiprows=1)
            pos = d[:, 0:3]
            b_ref_vec, r = _spherical_to_cartesian(pos, d[:, 5], d[:, 7],
                                                   d[:, 6])
            b_new_vec = field(pos)

            n_ref = np.linalg.norm(b_ref_vec, axis=1)
            n_new = np.linalg.norm(b_new_vec, axis=1)
            cos = (np.sum(b_ref_vec * b_new_vec, axis=1)
                   / np.maximum(n_ref * n_new, 1e-300))
            angle = np.degrees(np.arccos(np.clip(cos, -1.0, 1.0)))

            stats["rel"].append(np.abs(n_new - n_ref) / np.maximum(n_ref, 1e-300))
            stats["ang"].append(angle)
            stats["n"] += len(r)

            print(f"  shell {k:3d}  r = {r_k:.6f}  "
                  f"{'on a pfsspy node' if exact else 'BETWEEN nodes':16s}  "
                  f"median |dB|/B {np.median(stats['rel'][-1]):.2e}  "
                  f"median angle {np.median(angle):.3f}°")

            s = slice(None, None, stride)
            for row in zip(pos[s, 0], pos[s, 1], pos[s, 2], r[s], n_ref[s],
                           n_new[s], angle[s]):
                f.write("%d,%s\n" % (k, ",".join(f"{v:.9e}" for v in row)))

    rel = np.concatenate(stats["rel"])
    ang = np.concatenate(stats["ang"])
    return stats["n"], sum(on_node), len(shells), rel, ang


def write_surface(path, br, area):
    """Surface CSV in the solver's column layout, for the plot underlay.

    ``grad_r`` carries B_r with the same sign as the solver's surface output
    (checked against ``outputs/solver/results_pfss_cr2077_surface.csv``), so
    the two underlays use the same colour sense.
    """
    n_theta, n_phi = br.shape
    cos_theta, phi = grid_geometry(n_theta, n_phi)
    br_grid = br[::-1, :]
    ct, ph = np.meshgrid(cos_theta, phi, indexing="ij")
    xyz = _to_cart(1.0, ct.ravel(), ph.ravel())
    with open(path, "w") as f:
        f.write("x,y,z,area,potential,grad_r,grad_phi,grad_theta\n")
        for (x, y, z), b in zip(xyz, br_grid.ravel()):
            f.write(",".join(f"{v:.17e}" for v in
                             (x, y, z, area, 0.0, b, 0.0, 0.0)) + "\n")


# --------------------------------------------------------------------------

def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    print(f"Loading {os.path.relpath(args.magnetogram, REPO)} …")
    m, diag = load_boundary(args.magnetogram,
                            remove_monopole=not args.no_remove_monopole)
    n_theta, n_phi = diag["n_theta"], diag["n_phi"]
    n = n_theta * n_phi

    print(f"  native grid  N_theta = {n_theta}  N_phi = {n_phi}  N = {n}")
    print(f"  max |B_r|          {diag['max_br']:.6f} G "
          f"(notes: {REF['max_br']:.6f})")
    print(f"  unsigned flux      {diag['unsigned_flux']:.6f} "
          f"(notes: {REF['unsigned_flux']:.6f})")
    print(f"  signed flux        {diag['signed_flux']:.3e}")

    import pfsspy
    print(f"\nSolving with pfsspy {pfsspy.__version__}: "
          f"nrho = {args.nrho}, rss = {args.rss} …")
    t0 = time.time()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        output = pfsspy.pfss(pfsspy.Input(m, args.nrho, args.rss))
    print(f"  solved in {time.time() - t0:.1f} s")

    field = PfsspyField(output)

    if args.compare_shells:
        path = os.path.join(args.outdir, "field_agreement.csv")
        print(f"\nSampling pfsspy's B on the solver's shells "
              f"({os.path.relpath(args.compare_shells, REPO)}):")
        n_pts, n_exact, n_shells, rel, ang = write_shell_agreement(
            path, field, args.compare_shells, args.stride, args.rss,
            args.nrho)
        print(f"\n{n_pts} shared points, {n_exact}/{n_shells} shells exactly "
              f"on a pfsspy radial node:")
        print(f"  |B| relative difference  median {np.median(rel):.2e}   "
              f"95th {np.percentile(rel, 95):.2e}")
        print(f"  direction difference     median {np.median(ang):.3f}°   "
              f"95th {np.percentile(ang, 95):.3f}°")
        print(f"  wrote {os.path.relpath(path, REPO)} "
              f"(every {args.stride}th point)")
        return 0

    if args.compare_field:
        path = os.path.join(args.outdir, "field_agreement.csv")
        n_pts, rel, ang = write_field_agreement(path, field,
                                                args.compare_field)
        print(f"\nSampled pfsspy's B at {n_pts} points of "
              f"{os.path.relpath(args.compare_field, REPO)}:")
        print(f"  median |B| relative difference  {rel:.2e}")
        print(f"  median direction difference     {ang:.3f}°")
        print(f"  wrote {os.path.relpath(path, REPO)}")
        return 0

    # Every length derives from the mean surface point spacing, as in §4.
    h = np.sqrt(4.0 * np.pi / n)
    params = dict(ds=0.25 * h,
                  r_end=1.0 + 0.5 * h,
                  r_escape=args.rss,
                  max_steps=args.max_steps,
                  b_floor=1e-14 * diag["max_br"])
    r_seed = 1.0 + h
    print(f"\nTracing: h = {h:.9f}  seed r = {r_seed:.9f}  "
          f"ds = {params['ds']:.9f}  r_end = {params['r_end']:.9f}")

    surface_csv = os.path.join(args.outdir, "results_pfsspy_cr2077_surface.csv")
    write_surface(surface_csv, np.asarray(m.data, dtype=float), diag["area"])
    print(f"  wrote {os.path.relpath(surface_csv, REPO)}")

    modes = ["grid", "flux"] if args.seed_mode == "both" else [args.seed_mode]
    for mode in modes:
        # In 'mixed' the grid block comes first, so line ids 0 .. n_grid-1 are
        # the uniform lines and the rest the active-region ones — the same
        # order as concatenating the solver's two runs, which is what makes the
        # line ids line up across solvers.
        n_grid = args.n_theta * args.n_phi
        br_data = np.asarray(m.data, dtype=float)
        if mode == "grid":
            seeds = seeds_grid(r_seed, args.n_theta, args.n_phi)
            label = f"uniform {args.n_theta} × {args.n_phi}"
            suffix = "_grid"
        elif mode == "mixed":
            seeds = np.vstack([seeds_grid(r_seed, args.n_theta, args.n_phi),
                               seeds_flux(r_seed, br_data, args.n_seeds)])
            label = (f"uniform {args.n_theta} × {args.n_phi} + flux, "
                     f"{args.n_seeds}")
            suffix = "_mixed"
        else:
            seeds = seeds_flux(r_seed, br_data, args.n_seeds)
            label = f"flux, {args.n_seeds}"
            suffix = ""

        t0 = time.time()
        lines, statuses = trace(field, seeds, **params)
        n_closed = statuses.count("closed")
        n_open = statuses.count("open")
        other = len(statuses) - n_closed - n_open

        path = os.path.join(args.outdir,
                            f"fieldlines_pfsspy_cr2077{suffix}.csv")
        write_lines(path, lines, statuses, seeds)

        print(f"\n{label}: {len(lines)} lines in {time.time() - t0:.1f} s")
        print(f"  closed {n_closed}   open {n_open}"
              + (f"   other {other}" if other else ""))
        if mode == "mixed":
            # The notes have no counts for the combined set, but the two blocks
            # are just the two documented runs traced together, so each half is
            # still checkable against §5.
            for name, s, ref in (("uniform", statuses[:n_grid], REF["grid"]),
                                 ("flux   ", statuses[n_grid:], REF["flux"])):
                print(f"  {name} block: closed {s.count('closed')}   "
                      f"open {s.count('open')}"
                      f"   (notes: closed {ref[0]}   open {ref[1]})")
        else:
            ref = REF[mode]
            print(f"  notes:  closed {ref[0]}   open {ref[1]}")
        if other:
            # Interpolated field lines can take a longer path to R_ss than the
            # kernel-evaluated ones; the notes' 10000-step budget then cuts
            # them off short of the escape test.
            print(f"  {other} line(s) hit the step budget — rerun with "
                  f"--max-steps {4 * args.max_steps} to classify them")
        r_max = max(np.linalg.norm(l[:, 1:4], axis=1).max() for l in lines)
        print(f"  max radius reached  {r_max:.3f}")
        print(f"  wrote {os.path.relpath(path, REPO)}")
        last_path = path

    print("\nCompare with:\n"
          f"  python plot/plot_fieldlines.py "
          f"{os.path.relpath(last_path, REPO)} "
          f"--surface {os.path.relpath(surface_csv, REPO)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
