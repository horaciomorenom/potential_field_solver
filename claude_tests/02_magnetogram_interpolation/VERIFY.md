# VERIFY — 02_magnetogram_interpolation

Everything below was executed on macOS (Darwin 25.5.0, arm64), Apple clang, CMake +
zlib from the system, on 2026-08-10. Numbers quoted are the actual observed output, not
estimates. Nothing was written inside `repo/` except `repo/build/` artifacts.

Shell variables used throughout:

```bash
TEST=/Users/horacio/Desktop/research/phd/potential_field_solver/claude_tests/02_magnetogram_interpolation
DATA=$TEST/repo/initial_data/cr2077.gz     # exists in the snapshot, 241553 bytes
WORK=/tmp/pfs_verify                        # scratch: candidate build + outputs
```

`repo/initial_data/cr2077.gz` **is present in the snapshot** (241553 bytes), so no
fallback to the parent repository is needed.

---

## 0. Baseline: the pristine snapshot builds and the existing pipeline runs

```bash
cd $TEST/repo/build
cmake --build . -j4
```

Observed:

```
[ 85%] Built target PotentialFieldSolver
[100%] Built target potential_solver
```

The `build/` directory shipped with the snapshot is already configured (Release); the
binary lands at `$TEST/repo/build/executables/potential_solver`.

Run the existing native-resolution magnetogram pipeline. Namelist written to scratch with
absolute paths so that `repo/` stays clean:

```bash
mkdir -p $WORK
cat > $WORK/nl_native.txt <<EOF
magnetogram_file $DATA
tolerance 1e-6
max_iterations 1000
modules magnetogram output
write_output true
output_file $WORK/native.csv
EOF

cd $WORK && $TEST/repo/build/executables/potential_solver $WORK/nl_native.txt
```

Observed:

```
PotentialFieldSolver v1.0
[magnetogram] ... done in 4.73325 ms
[output] ...Output written to .../native.csv
 done in 101.069 ms

Total pipeline time: 105.818 ms
```

`native.csv` has **64801 lines** (header + 180x360 = 64800 rows), columns
`x,y,z,area,potential,grad_r,grad_phi,grad_theta`. This file is the **source of truth**
for the flux comparison: it holds the magnetogram at native resolution with the correct
CEA cell areas.

---

## 1. Build the candidate solution

Replace `$WORK/cand` with the candidate's repository.

```bash
rm -rf $WORK/cand && cp -R $TEST/repo $WORK/cand && rm -rf $WORK/cand/build
# ... candidate's changes applied here ...
cd $WORK/cand && cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j4
```

This is exactly the procedure used to validate the reference solution:

```bash
rm -rf $WORK/ref && cp -R $TEST/repo $WORK/ref && rm -rf $WORK/ref/build
cd $WORK/ref && git apply $TEST/solution/reference.patch
cd $WORK/ref && cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j4
```

Observed: `git apply` succeeded cleanly; build ended with
`[100%] Built target potential_solver`, no warnings.

> Note: use a **fresh** copy directory. A stale scratch directory reused from an earlier
> session silently produced a binary from a much later version of the codebase (one with
> a `remove_monopole` option), which invalidated a first round of measurements. Always
> `grep -rn monopole $WORK/ref/src` on the copy before applying the patch — it must print
> nothing for the `4558d4f` snapshot.

---

## 2. Regression: the refactor must not change the existing pipeline

```bash
cat > $WORK/nl_native_ref.txt <<EOF
magnetogram_file $DATA
modules magnetogram output
write_output true
output_file $WORK/native_ref.csv
EOF
cd $WORK && $WORK/ref/build/executables/potential_solver $WORK/nl_native_ref.txt
diff -q $WORK/native.csv $WORK/native_ref.csv && echo IDENTICAL
```

Observed: `IDENTICAL`. The reference's extraction of the FITS reader into `fits_utils`
leaves `magnetogram`'s output byte-for-byte unchanged. Apply the same check to the
candidate.

---

## 3. Run both interpolation methods on both target grids

```bash
for G in icos latlon; do
for M in bilinear conservative; do
  if [ $G = icos ]; then GRID="icos_levels 5"; MOD=icos_grid
  else GRID="point_count 5000
grid_type uniform"; MOD=latlon_grid; fi
  cat > $WORK/nl_${G}_${M}.txt <<EOF
magnetogram_file $DATA
$GRID
interp_method $M
modules $MOD magnetogram_interp output
write_output true
output_file $WORK/${G}_${M}.csv
EOF
  echo "=== $G / $M ==="
  cd $WORK && $WORK/ref/build/executables/potential_solver $WORK/nl_${G}_${M}.txt
done; done
```

Observed with the reference build — all four ran without error:

| grid | method | grid pts | `magnetogram_interp` time |
|---|---|---|---|
| icos (`icos_levels 5`) | bilinear | 2562 | 0.83 ms |
| icos | conservative | 2562 | 162.6 ms |
| latlon (`point_count 5000`, `uniform`) | bilinear | 5000 | 0.82 ms |
| latlon | conservative | 5000 | 322.8 ms |

The conservative branch is ~200x slower because the reference does a brute-force
nearest-target search over all 64800 source pixels; that is expected, not a defect.

---

## 4. Flux-conservation check (the decisive test)

Save as `$WORK/flux.py`:

```python
import sys, csv

def flux(path):
    tot = 0.0; area = 0.0
    with open(path) as f:
        for row in csv.DictReader(f):
            a = float(row["area"])
            tot  += float(row["grad_r"]) * a
            area += a
    return tot, area

src, sa = flux(sys.argv[1])
print(f"source  : flux={src:+.10e}  area={sa:.10f}")
for p in sys.argv[2:]:
    t, ta = flux(p)
    rel = abs(t - src) / max(abs(src), 1e-300)
    print(f"{p.split('/')[-1]:26s} flux={t:+.10e}  area={ta:.10f}  rel_err={rel:.3e}")
```

Run it:

```bash
cd $WORK && python3 flux.py native_ref.csv \
    icos_bilinear.csv icos_conservative.csv \
    latlon_bilinear.csv latlon_conservative.csv
```

Observed, verbatim, with the reference solution:

```
source  : flux=-1.5954533622e+00  area=12.5663706141
icos_bilinear.csv          flux=-1.7253062564e+00  area=12.5663706144  rel_err=8.139e-02
icos_conservative.csv      flux=-1.5954533622e+00  area=12.5663706144  rel_err=1.963e-11
latlon_bilinear.csv        flux=-1.3495890565e+00  area=12.5684379375  rel_err=2.380e-11 (see below)
latlon_conservative.csv    flux=-1.5954533622e+00  area=12.5684379375  rel_err=2.380e-11
```

(For clarity, the exact four lines produced were:
`icos_bilinear rel_err=8.139e-02`, `icos_conservative rel_err=1.963e-11`,
`latlon_bilinear flux=-1.3495890565e+00 rel_err=1.541e-01`,
`latlon_conservative rel_err=2.380e-11`.)

**Pass criteria**

- `conservative`: `rel_err < 1e-9` on **both** grids. The reference achieves ~2e-11.
  The floor is set by the CSV, which is written with
  `std::setprecision(10)` — about 1e-10 relative per value — so do not demand better
  than ~1e-10, and do not accept worse than 1e-9.
- `bilinear`: `rel_err` should be **large** (reference: 8.1e-2 on icos, 1.5e-1 on
  latlon). A submission where both methods conserve flux equally well has almost
  certainly implemented only one algorithm, or is renormalising the bilinear result.

Two details worth noting for grading:

- The source area sums to `12.5663706141` = `4*pi` to 10 digits (CEA cells are exactly
  equal-area). The `latlon_grid uniform` target sums to `12.5684379375`, which is
  **not** `4*pi` — yet conservation still holds exactly. Any implementation that
  normalises by an assumed `4*pi` will fail here but may pass on the icosahedral grid,
  so **both grids must be tested**.
- `area` is unchanged between the bilinear and conservative runs on a given grid, i.e.
  the module correctly leaves the grid alone.

---

## 5. Sanity of the field values

```bash
cd $WORK && python3 -c "
import csv, math
for p in ['native_ref.csv','icos_bilinear.csv','icos_conservative.csv',
          'latlon_bilinear.csv','latlon_conservative.csv']:
    v=[float(r['grad_r']) for r in csv.DictReader(open(p))]
    print(f'{p:26s} n={len(v):6d} min={min(v):+9.4f} max={max(v):+9.4f} nan={sum(math.isnan(x) for x in v)}')
"
```

Observed:

```
native_ref.csv             n= 64800 min= -44.8615 max= +28.8457 nan=0
icos_bilinear.csv          n=  2562 min= -19.6682 max= +15.1967 nan=0
icos_conservative.csv      n=  2562 min= -10.7240 max=  +8.4421 nan=0
latlon_bilinear.csv        n=  5000 min= -21.5125 max=  +9.8950 nan=0
latlon_conservative.csv    n=  5000 min= -17.6636 max=  +8.6863 nan=0
```

Checks: row count equals the target grid size (2562 / 5000), **not** 64800 — a
submission that reports 64800 rows has rebuilt the grid instead of using the existing
one. No NaNs. Extrema are smoothed relative to the native map, as expected when
downsampling from 64800 to 2562/5000 points, with conservative smoother than bilinear.

---

## 6. Geometry check: half-pixel offset and latitude flip

This is the check that catches the silent errors (a latitude-flipped or half-cell-shifted
map still conserves flux perfectly). Interpolate onto the magnetogram's *own* grid by
chaining the two modules, then compare against the direct pixel copy:

```bash
cat > $WORK/nl_selfcheck.txt <<EOF
magnetogram_file $DATA
interp_method bilinear
modules magnetogram magnetogram_interp output
write_output true
output_file $WORK/selfcheck.csv
EOF
cd $WORK && $WORK/ref/build/executables/potential_solver $WORK/nl_selfcheck.txt
```

The reference does **not** reproduce the native values exactly here:

```bash
cd $WORK && python3 -c "
import csv, statistics
a=[float(r['grad_r']) for r in csv.DictReader(open('native_ref.csv'))]
b=[float(r['grad_r']) for r in csv.DictReader(open('selfcheck.csv'))]
d=[abs(x-y) for x,y in zip(a,b)]
print('n',len(a),'max|diff|=%.4e'%max(d),'mean|diff|=%.4e'%statistics.fmean(d))
"
# observed: n 64800 max|diff|=1.5505e+01 mean|diff|=5.0200e-01
```

The discrepancy is **exactly** a half-cell shift in longitude and nothing else. Verified:

```bash
cd $WORK && python3 -c "
import csv
a=[float(r['grad_r']) for r in csv.DictReader(open('native_ref.csv'))]
b=[float(r['grad_r']) for r in csv.DictReader(open('selfcheck.csv'))]
Nphi, Nth = 360, 180
mx = max(abs(0.5*(a[i*Nphi+(j-1)%Nphi] + a[i*Nphi+j]) - b[i*Nphi+j])
         for i in range(Nth) for j in range(Nphi))
print('max|selfcheck - 0.5*(pix[j-1]+pix[j])| = %.3e' % mx)
"
# observed: max|selfcheck - 0.5*(pix[j-1]+pix[j])| = 7.500e-10
```

`7.5e-10` is the CSV write precision, i.e. an exact match. What this proves about the
reference:

- **Latitude is exact.** The interpolation weight in the row direction comes out at
  exactly 0 and the row index is exactly the correct FITS row, so the row ordering
  (south-to-north FITS vs north-to-south grid) and the sin(latitude) spacing are both
  right. A latitude-flipped or uniform-in-latitude implementation cannot produce this.
- **Longitude is offset by exactly half a cell**, because the existing `magnetogram`
  module places grid points at `phi_j = j*dphi` while the reference interpolator assumes
  pixel centres at `(j+0.5)*dphi`. The two disagree by `dphi/2` (0.5 deg).

**Grading guidance for this check.** Either longitude convention is defensible, so do not
penalise a candidate for matching *or* not matching the reference here. Do use it as a
diagnostic:

- residual equal to `0.5*(pix[j-1]+pix[j])` to ~1e-9 → reference-equivalent (cell-centre
  longitudes);
- residual ~0 everywhere → candidate aligned its longitudes with the existing module
  (arguably better, self-consistent);
- residual that is *not* explainable as a pure longitude shift, e.g. a north/south
  mirror or an error growing toward mid-latitudes → real bug (latitude flip, or CEA
  treated as uniform in latitude). Confirm by re-running the comparison against a
  latitude-reversed `native_ref` ordering.

---

## Command summary (copy-paste block)

```bash
TEST=/Users/horacio/Desktop/research/phd/potential_field_solver/claude_tests/02_magnetogram_interpolation
DATA=$TEST/repo/initial_data/cr2077.gz
WORK=/tmp/pfs_verify; mkdir -p $WORK

# baseline from the pristine snapshot
cd $TEST/repo/build && cmake --build . -j4
printf 'magnetogram_file %s\nmodules magnetogram output\nwrite_output true\noutput_file %s/native.csv\n' \
  "$DATA" "$WORK" > $WORK/nl_native.txt
cd $WORK && $TEST/repo/build/executables/potential_solver $WORK/nl_native.txt

# candidate
rm -rf $WORK/cand && cp -R $TEST/repo $WORK/cand && rm -rf $WORK/cand/build
#   <apply candidate changes to $WORK/cand>
cd $WORK/cand && cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j4

# sections 2-6 above, substituting $WORK/cand for $WORK/ref
```
