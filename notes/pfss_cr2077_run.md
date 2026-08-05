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

Runtime is ~97 s (flux) and ~120 s (uniform) on 12 threads. Tracing costs
O(N × steps × seeds) and the PFSS kernel multiplies the per-pair work by
L ≈ 43 correction terms, so this scales steeply with resolution.
