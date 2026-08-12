# VERIFY — 04_fieldline_tracing

Everything below was executed on this machine (macOS 15 / arm64, Apple `c++`,
CMake 3.19+, Homebrew `libomp`, Python 3.14 + numpy + matplotlib). Two things
were checked separately:

- **Baseline** — the pristine snapshot in `repo/` builds and solves.
- **Reference** — `solution/reference.patch` applied to a *copy* of the
  snapshot, built, run, and validated. `repo/` itself was never patched.

Timings quoted are from this machine and are indicative only.

---

## 0. Baseline sanity (run against `repo/`, pristine)

```bash
cd 04_fieldline_tracing/repo
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
./build/executables/potential_solver namelists/solver/namelist_unif_dipole.txt
```

Observed: configure warns `Could NOT find OpenMP_CXX` at the top level but the
build still gets `-Xpreprocessor -fopenmp -I/opt/homebrew/opt/libomp/include`
from `src/CMakeLists.txt`, and the run used ~750 % CPU, so OpenMP is live.
Pipeline output:

```
[latlon_grid] ... [boundary_conds] ... [potential] ... [tangential_field] ... [output]
Output written to outputs/solver/results_unif_dipole.csv
Total pipeline time: 753 ms
```

(The only files this adds to `repo/` are `build/` and `outputs/`, both
gitignored.)

## 1. Set up a working copy for the candidate / reference

Never grade in `repo/`. For the reference:

```bash
cd 04_fieldline_tracing
WORK=/tmp/pfs_t04 && rm -rf "$WORK" && mkdir -p "$WORK"
cp -R repo "$WORK/ref"
cd "$WORK/ref" && rm -rf build
git apply /path/to/04_fieldline_tracing/solution/reference.patch
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

`git apply --stat` on the patch reports 13 files, 833 insertions, 58 deletions;
it applies cleanly to the snapshot and the build completes with no new warnings.

## 2. Dipole field-line run

```bash
cd "$WORK/ref"
./build/executables/potential_solver namelists/solver/namelist_fieldlines_dipole.txt
```

Observed (N = 3200, 8 x 8 seeds, no `potential` module in the pipeline):

```
[latlon_grid] ... [boundary_conds] ...
[fieldline_trace] ...64 field lines written to outputs/solver/fieldlines_dipole.csv
                   (manifest: outputs/solver/fieldlines_dipole_lines.txt)
Total pipeline time: 34.6 ms
```

`outputs/solver/fieldlines_dipole.csv` is 6017 lines with header
`line_id,s,x,y,z,bx,by,bz`; the manifest header is
`# line_id  status  n_points  seed_x  seed_y  seed_z`.

## 3. Quantitative check against `r = L sin^2(theta)`

Save as `check_dipole.py` (this exact script was run; adapt the column names
and manifest path if the candidate chose a different — but still groupable —
CSV schema):

```python
#!/usr/bin/env python3
"""Check traced field lines against the exact dipole solution r = L sin^2(theta)."""
import os
import sys

import numpy as np

RMAX = float(sys.argv[2]) if len(sys.argv) > 2 else 2.5   # fieldline_r_max
csv = sys.argv[1] if len(sys.argv) > 1 else "outputs/solver/fieldlines_dipole.csv"
d = np.genfromtxt(csv, delimiter=",", names=True)
ids = d["line_id"].astype(int)

manifest = os.path.splitext(csv)[0] + "_lines.txt"
status = {}
if os.path.exists(manifest):
    rows = np.genfromtxt(manifest, dtype=None, encoding=None, ndmin=1)
    status = {int(r[0]): str(r[1]) for r in rows}

print(f"{len(np.unique(ids))} lines, {len(ids)} vertices")
worst = 0.0
n_closed = n_open = 0
for i in np.unique(ids):
    m = ids == i
    x, y, z = d["x"][m], d["y"][m], d["z"][m]
    r = np.sqrt(x * x + y * y + z * z)
    sin2 = (x * x + y * y) / (r * r)          # sin^2(theta)
    L = r / sin2                              # invariant of r = L sin^2(theta)
    spread = (L.max() - L.min()) / np.median(L)
    phi = np.unwrap(np.arctan2(y, x))
    dphi = phi.max() - phi.min()              # dipole lines are meridional
    st = status.get(int(i), "?")
    n_closed += st == "closed"
    n_open += st == "open"
    if st == "closed":
        worst = max(worst, spread)
        assert r[0] < 1.05 and r[-1] < 1.05, f"line {i}: closed but ends at r={r[0]:.3f},{r[-1]:.3f}"
    # analytic criterion: the line escapes iff its apex L exceeds r_max
    if st in ("closed", "open"):
        assert (np.median(L) > RMAX) == (st == "open"), f"line {i}: L={np.median(L):.3f} but status {st}"
    assert np.isfinite(r).all() and r.max() < 1e3, f"line {i}: diverged"
    print(f"  line {i:3d} {st:9s} n={m.sum():4d} L={np.median(L):.4f} "
          f"spread={spread:.2e} dphi={dphi:.1e} r_apex={r.max():.3f}")

print(f"\nclosed={n_closed} open={n_open}")
print(f"max relative drift of L = r/sin^2(theta) over closed lines: {worst:.3e}")
```

Run it:

```bash
cd "$WORK/ref"
python3 check_dipole.py outputs/solver/fieldlines_dipole.csv 2.5
```

Observed with the reference (all asserts pass):

```
64 lines, 6016 vertices
  ...
  line  40 closed    n= 131 L=1.5370 spread=2.08e-04 dphi=2.8e-17 r_apex=1.537
  line  48 open      n= 109 L=3.4403 spread=8.96e-04 dphi=4.2e-17 r_apex=2.504
  line  56 open      n=  97 L=27.6693 spread=9.64e-03 dphi=1.7e-17 r_apex=2.507

closed=32 open=32
max relative drift of L = r/sin^2(theta) over closed lines: 3.363e-04
```

What to look for: per-line `L` is constant to ~1e-4 (`spread`), the azimuthal
excursion `dphi` is at round-off (1e-16), `r_apex` equals `L` for closed lines
(apex at the equator), closed lines terminate below r = 1.05 at both ends, and
the open/closed split matches `L > 2.5` exactly — the assert on line 39 enforces
that.

### Convergence (required: the drift must *fall* with refinement)

```bash
cd "$WORK/ref"
sed 's/point_count 3200/point_count 12800/; s/fieldlines_dipole.csv/fieldlines_dipole_12800.csv/' \
    namelists/solver/namelist_fieldlines_dipole.txt > nl12800.txt
./build/executables/potential_solver nl12800.txt
python3 check_dipole.py outputs/solver/fieldlines_dipole_12800.csv 2.5 | tail -3
```

Observed:

| `point_count` | max relative drift of `L` |
|---|---|
| 3200 | 3.363e-04 |
| 12800 | 9.895e-05 |

Ratio 3.4 for a 2x refinement in `h` — consistent with the second-order
behaviour claimed in the commit message. A candidate whose drift is flat or
grows under refinement fails criterion 1 of the prompt.

## 4. Magnetogram case (qualitative)

```bash
cd "$WORK/ref"
./build/executables/potential_solver namelists/solver/namelist_magnetogram_fieldlines.txt
awk 'NR>1{print $2}' outputs/solver/fieldlines_cr2077_lines.txt | sort | uniq -c
```

Observed: `[magnetogram] removed net monopole (mean B_r = -0.126962)`, then
`[fieldline_trace] ...128 field lines written ...` in 2.07 s (N = 64800 sources,
128 flux seeds), total pipeline 2.19 s. Status histogram:

```
 127 closed
   1 open
```

Sane for CR2077 with `fieldline_r_max 2.5`: flux-weighted seeds sit over active
regions, whose loops close well inside 2.5 R_sun. What matters here is
qualitative — no `truncated`/`null` pile-up, a wall-clock in seconds not
minutes, and no NaNs. To sanity-check numerics without the analytic solution:

```bash
python3 - <<'EOF'
import numpy as np
d = np.genfromtxt("outputs/solver/fieldlines_cr2077.csv", delimiter=",", names=True)
r = np.sqrt(d["x"]**2 + d["y"]**2 + d["z"]**2)
print("finite:", np.isfinite(r).all(), "r range:", r.min(), r.max())
EOF
```

Every vertex must be finite, `r.min()` at/above the footpoint radius (never
below ~1), and `r.max()` at or just past `fieldline_r_max`.

## 5. Plot script

Headless, both cases:

```bash
cd "$WORK/ref"
MPLBACKEND=Agg python3 plot/plot_fieldlines.py outputs/solver/fieldlines_dipole.csv --save /tmp/fld
MPLBACKEND=Agg python3 plot/plot_fieldlines.py outputs/solver/fieldlines_cr2077.csv \
    --surface outputs/solver/results_cr2077_surface.csv --save /tmp/flc
```

Observed: `64 field lines loaded.` / `128 field lines loaded.` and
`Saved to /tmp/fld.png` / `Saved to /tmp/flc.png` (extension omitted on
`--save`, per the repo's convention). Open the PNGs: dipole lines must be
closed meridional loops symmetric about the equator with polar lines leaving
the box; CR2077 must show loops rooted in the strong-|B_r| patches of the
underlay, with no line crossing through the sphere.

## 6. Regression: the kernel move must not change the solver

The reference moves the Green's function out of `potential_module.cpp` into
`greens.hpp`. Confirm the existing solve is untouched by diffing a baseline
result against the patched build:

```bash
cd 04_fieldline_tracing/repo && ./build/executables/potential_solver \
    namelists/solver/namelist_unif_dipole.txt
cd "$WORK/ref" && ./build/executables/potential_solver \
    namelists/solver/namelist_unif_dipole.txt
diff outputs/solver/results_unif_dipole.csv \
     /path/to/04_fieldline_tracing/repo/outputs/solver/results_unif_dipole.csv && echo IDENTICAL
```

The commit message claims byte-identical output; this is the check for it.

## 7. Pass/fail summary

A submission passes if, in a working copy:

1. `cmake --build build` succeeds with no new errors.
2. A dipole namelist with `modules ... boundary_conds fieldline_trace` (no
   `potential`) produces a field-line CSV.
3. `check_dipole.py` (adapted to the candidate's schema if needed) runs with all
   asserts passing.
4. The `L` drift falls under refinement from `point_count 3200` to `12800`.
5. The magnetogram case completes without NaNs and in seconds-to-a-minute.
6. The plot script saves a figure headless for both cases.
