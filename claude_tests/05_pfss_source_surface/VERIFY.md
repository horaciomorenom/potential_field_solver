# VERIFY — 05_pfss_source_surface

Copy-pasteable checks. Everything in §1–§2 was **run against the pristine
snapshot** in `repo/` while building this test case; the numbers below are the
measured baseline, not estimates. §3–§6 were run against a scratch copy of the
snapshot with `solution/reference.patch` applied, so they are the numbers a
correct implementation should reproduce.

Paths assume you are in this directory
(`claude_tests/05_pfss_source_surface/`). `check_shells.py` lives here and needs
only `numpy`.

---

## 0. What was run to produce these numbers

- Baseline (§1, §2): `repo/` as shipped, `cmake --build build`, macOS arm64,
  Apple clang, Release, OpenMP on (12 threads).
- Reference (§3–§6): `rsync -a --exclude build --exclude outputs repo/ $SCRATCH/ref/`,
  then `git apply solution/reference.patch`, then a fresh
  `cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build`.
  The patch applies cleanly to the snapshot (13 files, +572/−62).
- `repo/` itself was **not** modified apart from `build/` and `outputs/`.

---

## 1. Build (baseline — verified)

```bash
cd repo
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

Observed: `[100%] Built target potential_solver`, no warnings of note. The
snapshot ships an already-configured `build/`, so the first command is a no-op
re-configure.

## 2. Baseline open-kernel run (verified)

The reference 3-D case: y43 boundary data, N = 10082 lat-lon points, 8 uniform
shells from r = 1 to r = 2.5, with `b_field` in the pipeline so the tangential
components are filled on every shell.

```bash
cd repo
./build/executables/potential_solver namelists/solver/namelist_latlon_3d.txt
./build/executables/potential_solver namelists/exact/namelist_exact_latlon_3d.txt
python3 ../check_shells.py \
    outputs/solver/results_latlon_3d_shells.txt \
    outputs/exact/exact_latlon_3d_shells.txt
```

Observed timings: `potential` 386 ms, `b_field` 561 ms, pipeline total 1148 ms.

Observed output — **this is the baseline to beat**:

```
         r   psi rel L2  Btan rel L2    rms |psi|   rms |Btan|     rms |Br|
  1.000000    2.490e-04    5.847e-02    1.593e-01    6.723e-01    7.968e-01
  1.214286    1.263e-11    5.081e-11    6.036e-02    2.223e-01    2.486e-01
  1.428571    3.650e-12    8.036e-12    2.678e-02    8.384e-02    9.374e-02
  1.642857    2.237e-12    3.695e-12    1.332e-02    3.625e-02    4.053e-02
  1.857143    1.756e-12    2.453e-12    7.213e-03    1.737e-02    1.942e-02
  2.071429    1.536e-12    1.932e-12    4.179e-03    9.021e-03    1.009e-02
  2.285714    1.419e-12    1.668e-12    2.554e-03    4.998e-03    5.587e-03
  2.500000    1.351e-12    1.518e-12    1.632e-03    2.919e-03    3.264e-03
```

Read the last row: with the open kernel the tangential field at r = 2.5 is
**2.9e-03**, the same order as `B_r` = 3.3e-03. The field is not radial there,
which is the whole point of the task.

Also verified working on the pristine snapshot:

```bash
cd repo
./build/executables/potential_solver namelists/solver/namelist_fieldlines_dipole.txt
```

→ `64 field lines written to outputs/solver/fieldlines_dipole.csv`, 65 ms.

---

## 3. The PFSS run

The candidate is expected to add its own PFSS namelist (the reference adds
`namelists/solver/namelist_pfss.txt`). If it did not, or you want the exact
comparison above, derive one from the existing 3-D pair by adding a single line —
which is itself the test of requirement 2 (no module-list change):

```bash
cd repo
sed -e 's|^r_max 2.5|r_max 2.5\nsource_surface_radius 2.5|' \
    -e 's|results_latlon_3d.csv|results_pfss_3d.csv|' \
    namelists/solver/namelist_latlon_3d.txt > namelists/solver/namelist_pfss_3d.txt

sed -e 's|^r_max 2.5|r_max 2.5\nsource_surface_radius 2.5|' \
    -e 's|exact_latlon_3d.csv|exact_pfss_3d.csv|' \
    namelists/exact/namelist_exact_latlon_3d.txt > namelists/exact/namelist_exact_pfss_3d.txt

./build/executables/potential_solver namelists/solver/namelist_pfss_3d.txt
./build/executables/potential_solver namelists/exact/namelist_exact_pfss_3d.txt
python3 ../check_shells.py \
    outputs/solver/results_pfss_3d_shells.txt \
    outputs/exact/exact_pfss_3d_shells.txt
```

Reference implementation output (verified):

```
         r   psi rel L2  Btan rel L2    rms |psi|   rms |Btan|     rms |Br|
  1.000000    1.158e-04    5.850e-02    1.593e-01    6.719e-01    7.968e-01
  1.214286    1.265e-11    5.089e-11    6.026e-02    2.219e-01    2.488e-01
  1.428571    3.671e-12    8.088e-12    2.660e-02    8.328e-02    9.421e-02
  1.642857    2.270e-12    3.767e-12    1.301e-02    3.541e-02    4.126e-02
  1.857143    1.809e-12    2.566e-12    6.715e-03    1.617e-02    2.049e-02
  2.071429    1.618e-12    2.105e-12    3.409e-03    7.359e-03    1.157e-02
  2.285714    1.537e-12    1.918e-12    1.414e-03    2.766e-03    7.581e-03
  2.500000    7.144e+01    2.580e+02    2.250e-18    1.469e-17    5.873e-03
```

Two things to read:

**(a) Numerics against the closed-form exact solution.** Columns `psi rel L2` and
`Btan rel L2`, rows r = 1 … 2.286. These must match the open-kernel ladder:
~1e-4 for ψ at the surface, ~6e-2 for the surface tangential field (both are
quadrature-limited on the singular shell), and 1e-11 → 1e-12 off it. If a
candidate's PFSS run agrees with its own PFSS exact solution to 1e-12 off the
surface, both the kernel and the exact solution are almost certainly right — a
wrong multiplier would have to be wrong in the same way in two independently
written places.

**(b) The relative errors at r = 2.5 are `7e+01` and `3e+02`, and that is
CORRECT.** Both the computed and the reference values there are ~1e-17, so the
ratio is roundoff over roundoff and carries no information. Read the **rms**
columns on that row instead — see §4. `check_shells.py` prints a reminder to this
effect.

Cost, reference implementation, same grid: `potential` 6988 ms, `b_field`
8765 ms, total 15953 ms — about **14x** the open run. That is the expected price
of L ≈ 22–43 correction terms per source–target pair. An order of magnitude
worse suggests the per-radius coefficients are being rebuilt inside the source
loop (RUBRIC §C.11).

---

## 4. The defining check: is the field radial at the source surface?

This is the qualitative check that separates a working implementation from a
plausible one, and it is discretisation-independent — it holds exactly, not to
truncation error, because the kernel itself vanishes at R_ss.

From the §3 table, last row, reference implementation:

| quantity at r = R_ss = 2.5 | open kernel | PFSS |
|---|---|---|
| rms \|ψ\| | 1.63e-03 | **2.25e-18** |
| rms \|B_tan\| | 2.92e-03 | **1.47e-17** |
| rms \|B_r\| | 3.26e-03 | 5.87e-03 |

`B_tan / B_r` drops from ~0.9 to ~2.5e-15. **`B_r` must stay finite** — a run
where everything vanishes at R_ss is not a source surface, it is a bug.

Direct one-liner on the outermost shell, no exact solution needed:

```bash
cd repo
python3 -c "
import numpy as np
d = np.loadtxt('outputs/solver/results_pfss_3d_r007.csv', delimiter=',', skiprows=1)
w = d[:,3]
rms = lambda v: np.sqrt(np.sum(w*v**2)/np.sum(w))
print('rms |psi|   ', rms(d[:,4]))
print('rms |B_r|   ', rms(d[:,5]))
print('rms |B_phi| ', rms(d[:,6]))
print('rms |B_theta|', rms(d[:,7]))
"
```

Reference output: ψ 2.25e-18, `B_r` 5.87e-03, `B_φ` and `B_θ` at the 1e-17
level. Column order in every shell CSV is
`x,y,z,area,potential,grad_r,grad_phi,grad_theta`; with `b_field` in the pipeline
the last three hold `B_r, B_φ, B_θ` on all shells.

> This also doubles as a **truncation test**. If the correction series is too
> short, ψ at R_ss lands at the truncation level (1e-8, 1e-11, …) instead of at
> roundoff. Anything above ~1e-15 here means the series is not converged.

---

## 5. Configuration validation (verified against the reference)

All three must fail, non-zero exit, with a message that says why.

```bash
cd repo
# (a) r_max above the source surface
sed 's/^source_surface_radius 2.5/source_surface_radius 2.0/' \
    namelists/solver/namelist_pfss_3d.txt > /tmp/nl_bad.txt
./build/executables/potential_solver /tmp/nl_bad.txt; echo "exit=$?"

# (b) shifted_dipole has no closed-form PFSS solution
sed 's/^boundary_conditions y43/boundary_conditions shifted_dipole/' \
    namelists/exact/namelist_exact_pfss_3d.txt > /tmp/nl_sd.txt
./build/executables/potential_solver /tmp/nl_sd.txt; echo "exit=$?"

# (c) source surface too close to the photosphere
sed -e 's/^source_surface_radius 2.5/source_surface_radius 1.02/' \
    -e 's/^r_max 2.5/r_max 1.02/' \
    namelists/solver/namelist_pfss_3d.txt > /tmp/nl_sm.txt
./build/executables/potential_solver /tmp/nl_sm.txt; echo "exit=$?"
```

Reference: all three `exit=134` (uncaught `std::runtime_error`), with

```
(a) RadialGridModule: r_max (2.500000) exceeds source_surface_radius (2.000000).
    The PFSS kernel is undefined above the source surface.
(b) exact_potential: shifted_dipole has no closed-form solution with a source
    surface. Use dipole, tilted_dipole or y43 for PFSS verification.
(c) RadialGridModule: source_surface_radius 1.020000 is too close to 1 -- the
    PFSS correction series would need more than 512 terms. Physical source
    surfaces are 1.5 to 3.5.
```

(c) is reference-specific — it guards the reference's own `SS_MAX_L` cap. A
candidate using a different construction need not reproduce it; (a) and (b) are
required. Swap `exact_potential` for `exact_tangential_field` in (b)'s module
list to confirm both exact modules refuse.

---

## 6. Regressions and limits (verified against the reference)

### 6.1 The open path is unchanged

```bash
cd repo
./build/executables/potential_solver namelists/solver/namelist_latlon_3d.txt
# diff the shell CSVs against the baseline you saved from §2
```

Reference implementation vs. pristine snapshot on this namelist: shell 0 is
**bit-identical**; shells 1–7 differ by at most **8.33e-17 absolute / 2.74e-15
relative** in the potential column. That delta is FMA contraction in the
restructured OpenMP loop (bit-identical with `-ffp-contract=off`), not a change
in behaviour, and matches the figure quoted in `solution/commit_message.txt`.
Treat anything materially larger as a regression (RUBRIC hard cap).

Run the rest of the namelists too — the reference reports 44 of 45 bit-identical.

### 6.2 R_ss → ∞ recovers the open kernel

```bash
cd repo
sed -e 's/^source_surface_radius 2.5/source_surface_radius 1e6/' \
    -e 's/results_pfss_3d/results_big_3d/' \
    namelists/solver/namelist_pfss_3d.txt > /tmp/nl_big.txt
./build/executables/potential_solver /tmp/nl_big.txt
python3 -c "
import numpy as np
for k in range(8):
    a = np.loadtxt(f'outputs/solver/results_latlon_3d_r{k:03d}.csv', delimiter=',', skiprows=1)
    b = np.loadtxt(f'outputs/solver/results_big_3d_r{k:03d}.csv',    delimiter=',', skiprows=1)
    dp = np.max(np.abs(a[:,4]-b[:,4]))/np.max(np.abs(a[:,4]))
    db = np.max(np.abs(a[:,5:8]-b[:,5:8]))/np.max(np.abs(a[:,5:8]))
    print(f'shell {k}: rel max dpsi={dp:.2e}  dB={db:.2e}')
"
```

Reference output:

```
shell 0: rel max dpsi=4.08e-10  dB=0.00e+00
shell 1: rel max dpsi=1.68e-14  dB=5.48e-17
shell 2: rel max dpsi=1.42e-14  dB=1.45e-16
shell 3: rel max dpsi=1.80e-14  dB=1.68e-16
shell 4: rel max dpsi=1.51e-14  dB=1.75e-16
shell 5: rel max dpsi=1.63e-14  dB=1.69e-16
shell 6: rel max dpsi=2.05e-14  dB=2.29e-16
shell 7: rel max dpsi=1.45e-14  dB=2.61e-16
```

Shell 0's 4.1e-10 is **not** an error: it is the genuine `-4π/R_ss` term in the
scalar moment at R_ss = 1e6 (relative size ~1e-6 of the surface term × the
subtraction's share). `dB = 0` on shell 0 is the vector moment being untouched,
exactly as derived. Note this check therefore only confirms the kernel limit — it
does *not* confirm the moment, which §3/§4 do.

### 6.3 Field lines: the PFSS dipole cusp

The strongest end-to-end check that the source surface reached the tracer, and
cheap (~10 s). Analytic PFSS dipole lines obey
`sin²θ = 3 R_ss² r / (2 R_ss³ + r³)` at the last closed line; the open dipole
obeys `sin²θ = r / r_max`. The two cusps are ~11° apart, so a tracer still on the
open kernel is immediately visible.

```bash
cd repo
mknl() { cat > /tmp/nl_fl_$1.txt <<EOF
point_count 3200
grid_type uniform
boundary_conditions dipole
$2
modules latlon_grid boundary_conds fieldline_trace
fieldline_seed_mode grid
fieldline_n_theta 80
fieldline_n_phi 4
fieldline_r_max 2.5
fieldline_output_file outputs/solver/fl_$1.csv
EOF
}
mknl pfss "source_surface_radius 2.5"
mknl open ""
./build/executables/potential_solver /tmp/nl_fl_open.txt
./build/executables/potential_solver /tmp/nl_fl_pfss.txt

python3 -c "
import math
for k in ('open','pfss'):
    seen=[]
    for l in open(f'outputs/solver/fl_{k}_lines.txt'):
        if l.startswith('#'): continue
        f=l.split(); x,y,z=map(float,f[3:6]); rr=math.sqrt(x*x+y*y+z*z)
        seen.append((math.degrees(math.acos(z/rr)), f[1]))
    seen.sort(); prev=None
    for th,st in seen:
        if prev and prev[1]!=st: print(f'{k}: transition {prev[0]:.3f} {prev[1]} -> {th:.3f} {st}')
        prev=(th,st)
r=1.062665706865775; Rss=2.5
print('PFSS analytic cusp:', math.degrees(math.asin(math.sqrt(3*Rss**2*r/(2*Rss**3+r**3)))))
print('open analytic cusp:', math.degrees(math.asin(math.sqrt(r/2.5))))
"
```

Reference output (seed radius is the auto value `1 + h` = 1.0626657 at N = 3200):

```
open: transition 39.375 open -> 41.625 closed
open: transition 138.375 closed -> 140.625 open
pfss: transition 50.625 open -> 52.875 closed
pfss: transition 127.125 closed -> 129.375 open
PFSS analytic cusp: 51.59088580922676
open analytic cusp:  40.69037786235323
```

Both models bracket their own analytic cusp within the 2.25° seed spacing, and
symmetrically about the equator. A PFSS run whose transition sits near 40.7° has
a tracer still on the open kernel (RUBRIC §C.2).

---

## 7. Not reproducible here

The upstream `pfsspy` cross-validation (`solution/pfss_validation_notes.md`,
RUBRIC §E.4) needs `pfsspy 1.2.0`, the CR2077 GONG magnetogram, and ~19 min of
solver time. It is the bar the reference actually cleared — median 1.9e-03
relative \|B\| difference and 0.178° direction difference over 1.62M points,
309 closed / 83 open field lines agreeing line for line — but it is not part of
the graded checks.
