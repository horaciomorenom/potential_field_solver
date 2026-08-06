# PFSS field-line run — CR2077, native grid

Complete specification of the run behind `plots/fieldlines_pfss_cr2077.png` and
`plots/fieldlines_pfss_cr2077_grid.png`. Written to be reproducible in a
different potential-field solver, so the physics and the discretisation are
stated in solver-agnostic terms and the parts that are specific to this code are
called out as such.

Namelist: `namelists/solver/namelist_pfss_fieldlines.txt`.

## 1. Model

| Quantity | Value |
|---|---|
| Model | PFSS — `∇²ψ = 0`, `B = −∇ψ`, in 1 ≤ r ≤ R_ss |
| Inner boundary | `B_r` prescribed at r = 1 (photosphere) |
| Outer boundary | `B_θ = B_φ = 0` at `R_ss = 2.5` |
| Units | r in solar radii, B in Gauss |

In this solver the field is evaluated by direct boundary-integral quadrature
rather than on a volumetric mesh (see `docs.md`), but that is an implementation
choice — the boundary-value problem above is the whole specification.

## 2. Input magnetogram

`initial_data/cr2077.gz` — NSO/GONG synoptic map, Carrington rotation 2077,
`DATE-OBS 2008-12-25`. This is deep solar minimum, which is why the figures show
large polar coronal holes and a low-latitude closed streamer belt.

| FITS key | Value |
|---|---|
| `NAXIS1 × NAXIS2` | 360 × 180 |
| `CTYPE1` / `CTYPE2` | `CRLN-CEA` / `CRLT-CEA` (cylindrical equal-area) |
| `CRPIX1` / `CRPIX2` | 180.5 / 90.5 |
| `CRVAL1` / `CRVAL2` | 180° / 0.0 |
| `CDELT1` / `CDELT2` | 1.0° longitude / 0.0111111 sine-latitude |
| `BUNIT` | GAUSS |
| `BITPIX` | −32 |

Processing applied, in order:

1. `BSCALE` / `BZERO` scaling.
2. Non-finite pixels (NaN/Inf) replaced by 0.
3. **Monopole removal**: the area-weighted mean of `B_r` is subtracted, since a
   net signed flux is unphysical. Residual after removal: `Σ B_r·A = 2.0e-12`.

## 3. Source grid — no interpolation

The CEA projection is uniform in sine-latitude, so the map maps **1:1** onto an
equal-area grid: the quadrature nodes are placed at the pixel centres and each
pixel is copied straight into `B_r`. There is no remapping step and no
interpolation error.

```
N_theta = 180        N_phi = 360        N = 64800

cos θ_i = 1 − (i+½)·Δμ ,  Δμ = 2/180  = 0.011111111 ,  i = 0..179
φ_j     = (j+½)·Δφ ,      Δφ = 2π/360 = 0.017453293 rad = 1° ,  j = 0..359
A_ij    = Δμ·Δφ = 1.939254724e-04   (constant; Σ A = 4π to machine precision)
```

Cell-centred in **both** directions. FITS rows run south-to-north and are
reversed to the grid's north-to-south order (`fits_row = N_theta − 1 − i`).

> A previous version of these figures upsampled the map bilinearly onto a
> 141 × 282 grid (N = 39762). That smoothed the boundary data measurably —
> peak `|B_r|` 37.33 G against 44.73 G native, unsigned flux 17.43 against
> 18.66 — so the native numbers below are the ones to match.

Boundary-data diagnostics on the native grid:

| Quantity | Value |
|---|---|
| `max \|B_r\|` | 44.734538 G |
| `Σ \|B_r\|·A` (unsigned flux) | 18.656892 |
| `Σ B_r·A` (residual signed flux) | 1.96e-12 |

## 4. Field-line tracing

Integrator: fixed-step **RK4** on `dx/ds = ±B/|B|`, arc-length parametrised,
traced in both directions from each seed and concatenated so `s = 0` at the
seed.

Termination, per direction: footpoint (`r < r_end`), escape (`r > R_ss`), step
budget exhausted, or a null (`|B| < b_floor`). A line is `closed` when both
directions reach a footpoint, `open` when either escapes.

All the lengths below are **derived at run time** from the mean surface point
spacing `h = √(4π/N) = 0.013925713`, so they change with N:

| Parameter | Value | Rule |
|---|---|---|
| Seed radius | 1.013925713 | `1 + h` |
| Step `ds` | 0.003481428 | `0.25 h` |
| Footpoint radius | 1.006962856 | `1 + 0.5 h` |
| Escape radius | 2.5 | `R_ss` |
| Max steps | 10000 | per direction |
| Null threshold `b_floor` | 4.473e-13 | `1e-14 · max\|B_r\|` |

The seed radius is **1.0139, not 1.0**. This solver's kernel is singular on the
surface, so seeds are lifted one mean spacing above it. A solver that can seed
at r = 1 will get a slightly different open/closed partition for seeds near a
coronal-hole boundary.

### Seeds

**Uniform (`fieldlines_pfss_cr2077_grid.png`, 192 lines):**

```
θ_i = π(i+½)/12 ,  i = 0..11        φ_k = 2πk/16 ,  k = 0..15
at r = 1.013925713
```

Cell-centred in colatitude so no seed lands exactly on a pole; **not**
cell-centred in longitude.

**Flux-weighted (`fieldlines_pfss_cr2077.png`, 200 lines):** the 200 surface
points with the largest `|B_r|·A`, lifted to r = 1.013925713.

## 5. Results

| Seeding | Lines | Closed | Open |
|---|---|---|---|
| uniform 12 × 16 | 192 | 125 | 67 |
| flux, 200 | 200 | 184 | 16 |

The uniform seeding gives the global topology and is the figure worth comparing
against: open flux filling both polar coronal holes and running radially to the
source surface, closed loops confined to low latitudes.

Two cross-checks worth repeating elsewhere:

* The uniform-seeded counts (125/67) are **identical** on the native 360 × 180
  grid and on the interpolated 141 × 282 one. The global open/closed structure
  does not depend on the source discretisation.
* The flux-seeded counts are **not** stable across grids (184/16 native against
  175/25 interpolated). That is a seeding artifact — "the 200 strongest
  `|B_r|·A` points" selects different physical locations on a different grid —
  not a change in the field.

Open lines stop at r = 2.504, one RK4 step past R_ss, because the escape test
runs after the step is taken.

## 6. Notes for cross-solver comparison

* **Statuses depend on the termination radii, not only on the physics.** A line
  counts as `closed` only when both ends fall below r = 1.00696. Terminating at
  exactly r = 1 will shift the counts for lines near the open/closed boundary.
* **Seed radius**, as above: 1.0139, not 1.0.
* **Monopole removal matters.** GONG maps carry a small net signed flux; leaving
  it in changes the open-flux budget.
* The tracer here evaluates `B` directly from the analytically differentiated
  boundary-integral kernel at arbitrary points, so there is no interpolation
  from a mesh at any RK4 stage. A finite-difference solver will carry an
  additional interpolation error per step that this run does not have.

## 7. Reproducing

```bash
./build/executables/potential_solver namelists/solver/namelist_pfss_fieldlines.txt
python plot/plot_fieldlines.py outputs/solver/fieldlines_pfss_cr2077.csv \
       --surface outputs/solver/results_pfss_cr2077_surface.csv \
       --save plots/fieldlines_pfss_cr2077.png
```

For the uniformly-seeded figure, replace `fieldline_seed_mode flux` /
`fieldline_n_seeds 200` with `fieldline_seed_mode grid` / `fieldline_n_theta 12`
/ `fieldline_n_phi 16`.

## 8. Field comparison against pfsspy, on a log-r shell grid

`namelists/solver/namelist_pfss_shells.txt` evaluates **B** on 25 shells,
uniform in log r from 1 to 2.5 (`radial_grid_type log`). pfsspy meshes radially
in ρ = log r on [0, log R_ss], so with `nrho 120` these 25 shells land on every
5th of its radial nodes — exactly, to <1e-12 in ρ. The comparison therefore
carries **no radial interpolation error**.

```bash
./build/executables/potential_solver namelists/solver/namelist_pfss_shells.txt   # ~19 min
python pfsspy_cr2077.py --compare-shells outputs/solver/shells_pfss_cr2077_shells.txt
python plot/plot_field_agreement.py outputs/pfsspy/field_agreement.csv \
       --traces outputs/solver/fieldlines_pfss_cr2077_grid.csv \
                outputs/pfsspy/fieldlines_pfsspy_cr2077_grid.csv \
       --save plots/field_agreement_pfsspy.png
```

1 620 000 shared points (25 × 64800):

| Quantity | median | 95th pct |
|---|---|---|
| `\|B\|` relative difference | 1.90e-03 | 2.65e-02 |
| direction difference | 0.178° | 2.671° |

Structure in radius, which is the point of the shell grid:

| r | median `\|ΔB\|/\|B\|` | median angle |
|---|---|---|
| 1.000 (surface) | 1.5e-01 | 11.57° |
| 1.039 | 8.2e-03 | 0.57° |
| 1.08 – 1.8 | ~1.4e-03 | 0.08 – 0.19° |
| 2.500 (R_ss) | 2.8e-03 | 0.49° |

The surface shell is the outlier by two orders of magnitude, and it is pfsspy's
discretisation, not this solver's: shell 0's computed `B_r` reproduces the
prescribed boundary data to 2.8e-13 G, whereas pfsspy differs there by 0.80 G
rms in `B_r` (against 2.13 G rms signal) and 1.17 G rms tangentially (against
1.98 G). Its `bg` array at ρ = 0 is a corner average of face-centred values,
i.e. smoothed boundary data.

**What is still not exact.** The radii coincide; the horizontal positions do
not. The quadrature nodes here are the CEA pixel *centres*, while pfsspy's
field lives on its cell *corners*, so sampling it needs a 2-D interpolation
evaluated at the farthest point from any node. These numbers are therefore an
upper bound on the disagreement, not a measurement of pfsspy's nodal values.
Removing that would need target points decoupled from the source grid.

## 9. Reproducing (cont.)

Runtime is ~97 s (flux) and ~120 s (uniform) on 12 threads. Tracing costs
O(N × steps × seeds) and the PFSS kernel multiplies the per-pair work by
L ≈ 43 correction terms, so this scales steeply with resolution.

## 10. Combined seeding (uniform + active region)

Neither seeding alone gives a usable picture: the uniform 12 × 16 set covers the
globe but under-samples the active regions, and the flux set resolves the AR
bundles but says nothing about the rest of the disk. Tracing both seed sets
together fixes that, and does not change any line — the seeds do not interact,
so each half reproduces its §5 counts exactly:

| block | seeds | closed | open |
|---|---|---|---|
| uniform 12 × 16 | 192 | 125 | 67 |
| flux, 200 | 200 | 184 | 16 |
| **combined** | **392** | **309** | **83** |

pfsspy grows a `mixed` seed mode for this (`--seed-mode mixed`), emitting the
grid block first and the flux block second. The solver has no combined mode —
one `fieldline_seed_mode` per run — so its side is the concatenation of its two
existing runs in that same order:

```bash
python pfsspy_cr2077.py --seed-mode mixed --nrho 120 --max-steps 60000
python plot/merge_fieldlines.py outputs/solver/fieldlines_pfss_cr2077_mixed.csv \
       outputs/solver/fieldlines_pfss_cr2077_grid.csv \
       outputs/solver/fieldlines_pfss_cr2077.csv

python plot/plot_fieldlines.py outputs/solver/fieldlines_pfss_cr2077_mixed.csv \
       --surface outputs/solver/results_pfss_cr2077_surface.csv \
       --source "potential_solver (this repo, boundary-integral kernel)" \
       --save plots/fieldlines_pfss_cr2077_mixed.png
python plot/plot_fieldlines.py outputs/pfsspy/fieldlines_pfsspy_cr2077_mixed.csv \
       --surface outputs/pfsspy/results_pfsspy_cr2077_surface.csv \
       --source "pfsspy 1.2.0 (finite difference, nrho = 120)" \
       --save plots/fieldlines_pfsspy_cr2077_mixed.png

python plot/plot_field_agreement.py outputs/pfsspy/field_agreement.csv \
       --traces outputs/solver/fieldlines_pfss_cr2077_mixed.csv \
                outputs/pfsspy/fieldlines_pfsspy_cr2077_mixed.csv \
       --labels "potential_solver" "pfsspy 1.2.0" \
       --save plots/field_agreement_pfsspy_mixed.png
```

`--source` is what keeps the two field-line figures apart: same seeds, same
view, same statuses, so the title is the only thing that says which code
evaluated B.

`--max-steps 60000` is needed for the same reason as the flux run alone (§5 of
the pfsspy script's docstring): interpolated lines take a longer path to R_ss
and six of them truncate at the notes' 10000.

**Agreement of the combined sets.** Ordering the two blocks identically makes
`line_id` mean the same thing on both sides, so the comparison is per line:

* seeds agree to 2.2e-16 in every coordinate — the same 392 points;
* all 392 statuses agree, line for line;
* symmetric Hausdorff separation: median 3.63e-03 R_sun, i.e. one RK4 step
  (ds = 3.48e-03), which is the floor this measure can reach.

The worst line is 135 at 1.41 R_sun, a uniform-block seed at colatitude 127.5°,
longitude 157.5°. Both solvers call it closed, but this solver's line reaches a
footpoint in 11 steps while pfsspy's loops for 785. The seed sits only h above
the surface over a strong flux concentration, so which footpoint the line falls
into is decided by a B difference far smaller than the resulting path
difference — the §8 surface-shell discrepancy showing up in the traces. This is
a sensitivity of the seed placement, not a disagreement about the field.

## 11. The same magnetogram on a Gauss-Legendre grid

The runs above use the CEA pixels themselves as quadrature nodes — equal area,
no interpolation, second-order accurate. This run swaps the quadrature for a
Gauss-Legendre grid of the same size (`point_count 64800` → 180 × 360, GL roots
in cos θ) and bilinearly interpolates `B_r` onto it with the
`magnetogram_interp` module. GL integrates spherical harmonics exactly to
degree 2·Nθ − 1, so the quadrature error drops; the price is that the boundary
data is now a resampling of the map rather than the map.

```bash
./build/executables/potential_solver namelists/solver/namelist_pfss_fieldlines_gl_grid.txt  # 129 s
./build/executables/potential_solver namelists/solver/namelist_pfss_fieldlines_gl.txt       # 101 s
python plot/merge_fieldlines.py outputs/solver/fieldlines_pfss_gl_cr2077_mixed.csv \
       outputs/solver/fieldlines_pfss_gl_cr2077_grid.csv \
       outputs/solver/fieldlines_pfss_gl_cr2077.csv
python plot/plot_fieldlines.py outputs/solver/fieldlines_pfss_gl_cr2077_mixed.csv \
       --surface outputs/solver/results_pfss_gl_cr2077_surface.csv \
       --source "potential_solver (Gauss-Legendre grid, bilinear interp)" \
       --save plots/fieldlines_pfss_gl_cr2077_mixed.png
```

**The resampling costs more than the quadrature gains.** On the same 64800
nodes:

| | max \|B_r\| | unsigned flux |
|---|---|---|
| native CEA | 44.734538 G | 18.656892 |
| GL + bilinear | 34.413919 G | 17.101826 |

Peaks are clipped by 23 % and 8 % of the unsigned flux is gone — the same
smoothing §3 records for the earlier 141 × 282 upsample, and for the same
reason: bilinear interpolation of a field sampled at its own Nyquist limit.

**Topology is unmoved by it.** 310 closed / 82 open against 309 / 83 for the
native run. Over the uniform 12 × 16 block — the only seeds that are identical
across all three runs, since flux seeding ranks pixels and so picks different
points once the data is smoothed (median seed offset 1.36 R_sun) — all 192
statuses agree with both the native run and pfsspy, line for line.

**Distance from pfsspy roughly doubles**, sampled the same way for both
(`--compare-field`, pfsspy's B at every vertex of the solver's own traces):

| | median \|ΔB\|/\|B\| | median angle | median trace separation (192 uniform lines) |
|---|---|---|---|
| native CEA | 1.74e-03 | 0.156° | 4.79e-03 R_sun |
| GL + bilinear | 3.35e-03 | 0.284° | 6.27e-03 R_sun |

```bash
python pfsspy_cr2077.py --compare-field outputs/solver/fieldlines_pfss_gl_cr2077_mixed.csv \
       --nrho 120 --outdir outputs/pfsspy_gl
python plot/plot_field_agreement.py outputs/pfsspy_gl/field_agreement.csv \
       --traces outputs/solver/fieldlines_pfss_gl_cr2077_grid.csv \
                outputs/pfsspy/fieldlines_pfsspy_cr2077_grid.csv \
       --labels "potential_solver (GL interp)" "pfsspy 1.2.0" \
       --save plots/field_agreement_pfsspy_gl.png
```

and the same against `outputs/solver/fieldlines_pfss_cr2077_mixed.csv` into
`outputs/pfsspy_native/` for `plots/field_agreement_pfsspy_native.png`. Note
panels (a)–(c) there sample all 392 lines while (d) is restricted to the 192
uniform ones, which are the only ones that pair up.

pfsspy reads the same CEA pixels this solver's native run does, so moving to GL
moves away from it — that is the interpolation showing up, not a quadrature
verdict. GL is worth having when the boundary data is a harmonic expansion that
can be evaluated at the nodes; for a pixel map at native resolution it is not.

## 12. The paired figure

`plots/fieldlines_cr2077_pair.png` puts the two combined-seed traces in one
figure for use next to the abstract. Both panels share the camera, the axis
limits and one legend, so nothing but the field can differ between them; the
titles carry the solver name and nothing else, and the axes are off by default
(`--axes` restores them) since r = 1 is the photosphere and every open line
ends at R_ss = 2.5.

```bash
python plot/plot_fieldlines_pair.py \
       outputs/solver/fieldlines_pfss_cr2077_mixed.csv \
       outputs/pfsspy/fieldlines_pfsspy_cr2077_mixed.csv \
       --labels "Boundary Integral Solver" "pfsspy" \
       --surface outputs/solver/results_pfss_cr2077_surface.csv \
                 outputs/pfsspy/results_pfsspy_cr2077_surface.csv \
       --save plots/fieldlines_cr2077_pair.png
```

Caption material: 392 field lines from a combined seeding — uniform 12 × 16
plus the 200 strongest |B_r|·A points — on CR2077 at R_ss = 2.5. Both solvers
return 309 closed and 83 open, agreeing line for line.
