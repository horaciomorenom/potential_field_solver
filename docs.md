# potential_field_solver

A minimal C++ simulation framework for potential-field problems on structured and spherical grids. Modelled after [fast-sphere-sums](https://github.com/cygnari/fast-sphere-sums).

## Building

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

Requires a C++17 compiler and **zlib** (`find_package(ZLIB REQUIRED)` — used to
read gzipped FITS magnetograms).

The executable is placed at `build/executables/potential_solver`.

---

## Running

```bash
./build/executables/potential_solver                                   # uses namelist.txt in cwd
./build/executables/potential_solver namelists/solver/namelist_ico.txt # explicit config file
```

Run from the repo root (input and output paths in the namelists are resolved
relative to the working directory). There is no default `namelist.txt` in the
repo — pass one of the provided namelists explicitly. They live under
`namelists/`, grouped by purpose: `namelists/solver/` (`namelist_ico.txt`,
`namelist_latlon.txt`, `namelist_magnetogram.txt`), `namelists/exact/`
(`namelist_exact_ico.txt`, `namelist_exact_latlon.txt`), and `namelists/tests/`.
Solver output CSVs are written under `outputs/<category>/` (gitignored; created
automatically).

---

## Configuration — namelist

Every run is controlled by a plain-text namelist. Lines starting with `#` are comments.

| Key | Type | Default | Description |
|---|---|---|---|
| `point_count` | int | 256 | Target grid points (sizes the lat-lon grid) |
| `grid_type` | string | `uniform` | Grid type — meaning depends on the grid module (see below) |
| `icos_levels` | int | 3 | Icosahedral refinement levels (see below) |
| `n_radial` | int | 1 | Number of spherical shells (see *Radial grid*). `1` = surface-only solve |
| `r_max` | double | 1.0 | Radius of the outermost shell; the innermost is always r = 1 |
| `radial_grid_type` | string | `uniform` | Radial spacing. Only `uniform` is implemented |
| `boundary_conditions` | string | `dipole` | Boundary condition type (see below) |
| `tolerance` | double | 1e-6 | Solver convergence tolerance |
| `max_iterations` | int | 1000 | Maximum solver iterations |
| `magnetogram_file` | string | — | Path to a gzipped FITS magnetogram |
| `interp_method` | string | `bilinear` | Magnetogram remap method (`bilinear` \| `conservative`) |
| `remove_monopole` | bool | `true` | Subtract the area-weighted mean B_r after loading a magnetogram (the Green's function assumes zero net signed flux) |
| `write_output` | bool | true | Write results CSV |
| `output_file` | string | `results.csv` | Output file path |
| `fieldline_seed_mode` | string | `grid` | Field-line seeding: `grid` (uniform θ×φ) \| `flux` (strongest-\|B_r\| surface points) |
| `fieldline_n_theta` | int | 8 | `grid` mode: seed rows in colatitude |
| `fieldline_n_phi` | int | 16 | `grid` mode: seed columns in longitude |
| `fieldline_n_seeds` | int | 128 | `flux` mode: number of seeds |
| `fieldline_r_seed` | double | 0 (auto) | Seed radius; auto = 1 + h with h = √(4π/N) |
| `fieldline_step` | double | 0 (auto) | RK4 arc-length step; auto = 0.25 h |
| `fieldline_r_end` | double | 0 (auto) | Footpoint termination radius; auto = 1 + 0.5 h |
| `fieldline_r_max` | double | 2.5 | Escape radius — lines crossing it are `open` |
| `fieldline_max_steps` | int | 10000 | Step budget per direction per line |
| `fieldline_output_file` | string | `outputs/fieldlines.csv` | Field-line polyline CSV path |
| `modules` | list | — | Pipeline stages, space-separated, in execution order |

> Note: keys that are not recognised by the parser (e.g. `integration_method`,
> still present in some example namelists) are silently ignored — see
> `read_namelist` in `src/io_utils.cpp` for the authoritative key list.

**`grid_type` meaning is module-dependent:**

| Grid module | Accepted `grid_type` values |
|---|---|
| `latlon_grid` | `uniform` (uniform in θ) \| `uniform_cos_theta` (equal-area) \| `gauss_legendre` (GL nodes in cos θ) |
| `icos_grid` | ignored (always icosahedral) |

**Icosahedral point counts** (`10 × 4^(levels−1) + 2`):

| `icos_levels` | Points |
|---|---|
| 1 | 12 |
| 2 | 42 |
| 3 | 162 |
| 4 | 642 |
| 5 | 2 562 |
| 6 | 10 242 |

---

## Pipeline

The pipeline is a linear sequence of modules defined by the `modules` key in the namelist. At startup the executable reads the config, then calls `execute(cfg, state)` on each named module in order.

```
namelist.txt
     │
     ▼
 RunConfig         (read once, immutable during the run)
     │
     ▼
 SimState ──► [module 1] ──► [module 2] ──► … ──► [module N]
```

### `RunConfig`  (`src/include/structs.hpp`)

Immutable view of the namelist. Every module receives a `const RunConfig&` — it can read parameters but not change them.

```cpp
struct RunConfig {
    int point_count = 256;
    std::string grid_type = "uniform";
    int icos_levels = 3;
    std::string boundary_conds = "dipole";   // key is "boundary_conditions"
    double tolerance = 1e-6;
    int max_iterations = 1000;
    bool write_output = true;
    std::string output_file = "results.csv";
    std::string magnetogram_file;           // path to gzipped FITS magnetogram
    std::string interp_method;              // bilinear | conservative
    std::vector<std::string> modules;       // pipeline execution order
};
```

### `SimState`  (`src/include/structs.hpp`)

Mutable state passed by reference through the whole pipeline. Each module reads whatever it needs and writes whatever it produces.

```cpp
struct SimState {
    // Grid coordinates (z == 0 for planar grids)
    std::vector<double> x, y, z;

    // Quadrature weights (sphere areas, line spacings, …)
    std::vector<double> areas;

    // Radial shells; radii[0] == 1 is the source surface
    std::vector<double> radii{1.0};
    int n_radial = 1;

    // Field arrays
    std::vector<double> potential;   // scalar potential ψ — 3-D, length n_radial*n_surface
    std::vector<double> grad_r;      // radial component of grad(ψ)      — normal derivative ∂ψ/∂n
    std::vector<double> grad_phi;    // azimuthal component of grad(ψ)   — longitude direction
    std::vector<double> grad_theta;  // polar component of grad(ψ)        — co-latitude direction

    int    point_count    = 0;       // surface points (== n_surface)
    int    n_surface      = 0;
    double solve_residual = 0.0;
};
```

**Layout.** The sources of the boundary integral always lie on the unit sphere,
so `x y z areas grad_r grad_theta grad_phi` stay one-dimensional with length
`n_surface` and are never replicated per shell — target coordinates are formed
on the fly as `r_k · (x, y, z)`. Only `potential` carries the radial dimension,
laid out **shell-major** (radius slowest, surface index fastest) through the
single helper in `src/include/grid3d.hpp`:

```cpp
idx3(k, i, n_surface) = k * n_surface + i
```

Shell `k` therefore occupies the contiguous range `[k·n_surface, (k+1)·n_surface)`,
which is bit-for-bit the layout every surface-only module already expects. Keep
this the only place the flattening is written down — the Kokkos port replaces
the flat buffer with a rank-2 `View` whose layout is deliberately unspecified
(see `kokkos.md`).

---

## Built-in modules

| Name | Class | What it does |
|---|---|---|
| `latlon_grid` | `LatLonGridModule` | 2D latitude-longitude grid on the unit sphere, fills `x y z areas` |
| `icos_grid` | `IcosGridModule` | Icosahedral grid on the unit sphere, fills `x y z areas` |
| `radial_grid` | `RadialGridModule` | Builds the radial shells and sizes the 3-D `potential`; run **after** a surface grid module |
| `boundary_conds` | `BoundaryCondsModule` | Sets `grad_r` from an analytic boundary condition (see below) |
| `magnetogram` | `MagnetogramModule` | Reads a gzipped FITS magnetogram, builds a matching equal-area grid **and** sets `grad_r` in one step |
| `magnetogram_interp` | `MagnetogramInterpModule` | Remaps a FITS magnetogram onto the existing grid (`bilinear` or `conservative`) |
| `potential` | `PotentialModule` | Evaluates the boundary integral Ψ = 1/(4π) Σ (∂Ψ/∂n) G dS via direct quadrature |
| `exact_potential` | `ExactPotentialModule` | Sets `potential` from an analytic formula (ground-truth reference) |
| `tangential_field` | `TangentialFieldModule` | Computes the tangential field components `grad_phi` `grad_theta` from `potential` by finite differences (`uniform`, `uniform_cos_theta`, `icosahedral`; **rejects `gauss_legendre`**) |
| `exact_tangential_field` | `ExactTangentialFieldModule` | Sets `grad_phi` `grad_theta` from analytic derivatives of the potential (ground-truth reference; any grid) |
| `output` | `OutputModule` | Writes all fields to CSV |
| `fieldline_trace` | `FieldlineModule` | Traces magnetic field lines of B = −∇Ψ by RK4 through the boundary integral's target gradient; writes its own polyline CSV (see below) |

### Boundary conditions (`boundary_conditions` key)

Set by `BoundaryCondsModule`. All conditions set `grad_r` = the radial component of the magnetic field B_r = −∂ψ/∂r on the unit sphere.

| Value | Formula for `grad_r` |
|---|---|
| `dipole` | 2 cos θ = 2z |
| `tilted_dipole` | 2(x sin α + z cos α), α = 45° from +z toward +x |
| `shifted_dipole` | source at r₀ = (½, 0, 0), m = ẑ:  z·(3x·dx + 3y² − D² + 3z²)/D⁵, dx = x−½, D = \|r−r₀\| |
| `y43` | 5·z·x(x²−3y²) — radial field of the real spherical harmonic Y₄³ (B_r = (l+1)Y, l = 4) |

Any other value throws `Unknown boundary_conditions`.

### Lat-lon grid types (`latlon_grid` module)

| `grid_type` | Nodes in θ | Area weight | Quadrature |
|---|---|---|---|
| `uniform` | θ_i = (i+½)Δθ | sin θ_i · Δθ · Δφ | midpoint rule, 2nd order |
| `uniform_cos_theta` | cos θ_i = 1 − (i+½)Δμ | Δμ · Δφ (constant) | midpoint rule in μ, 2nd order |
| `gauss_legendre` | roots of P_Ntheta in μ = cos θ | w_i · Δφ | **exact to degree 2·Ntheta−1** |

Despite the equiangular nodes, `uniform` is **not** Gauss-Legendre: it is the
midpoint rule with the spherical Jacobian folded into the weight. Neither
midpoint rule integrates a general spherical harmonic exactly, and both already
err at degree l = 2. Measured at Ntheta = 16 (exact value is 0 for each column):

| `grid_type` | Σ area − 4π | ∫Y₂₀ dS | ∫Y₆₀ dS |
|---|---|---|---|
| `uniform` | 2.0e-2 | 4.1e-2 | 3.5e-1 |
| `uniform_cos_theta` | −8.7e-11 | −4.9e-2 | −2.7e+0 |
| `gauss_legendre` | 6.6e-11 | 1.2e-10 | −5.6e-10 |

(`uniform_cos_theta` is equal-area by construction, so it integrates a constant
exactly, but it is no better than `uniform` at higher degree — and worse at l = 6.)

**Order of operations matters.** A better quadrature rule achieves *nothing* on
its own: the O(h) singular near field dominates the O(h²) quadrature error, and
`gauss_legendre` without singularity subtraction performs identically to
`uniform` (1.837e-1 vs 1.845e-1 at N = 50). Only once subtraction has removed
that bottleneck does the rule become the limiting term. Together they give:

| N | `uniform` + sub | `gauss_legendre` + sub | GL gain |
|---|---|---|---|
| 800 | 4.16e-4 | 4.05e-4 | 1.0× |
| 3200 | 1.14e-4 | 5.27e-5 | 2.2× |
| 25538 | 1.65e-5 | 2.40e-6 | 6.9× |
| 102152 | 4.31e-6 | 3.01e-7 | 14.3× |
| order in h | 1.95 → 2 | **2.99 → 3** |

So the ladder is: O(h) singularity-limited → O(h²) after subtraction,
quadrature-limited → O(h³) with `gauss_legendre` as well.

`gauss_legendre` is incompatible with the finite-difference `tangential_field`
module (see below) and with the CEA magnetogram mapping, which expects
`uniform_cos_theta`.

### Radial grid (`radial_grid` module)

Extends the solve from the unit sphere to a stack of spherical shells. Nodes are
placed **on** the surface:

```
r_k = 1 + k·dr,   dr = (r_max − 1)/(n_radial − 1),   k = 0 … n_radial−1
```

so shell 0 sits exactly at r = 1 and reproduces the surface-only solve
byte-for-byte, self-interaction term included. With `n_radial 1` (the default)
nothing changes anywhere in the pipeline.

The module must run **after** a surface grid module — it needs `point_count` —
and before `potential`:

```
modules latlon_grid radial_grid boundary_conds potential output
```

Only the evaluation points move outward; the sources, the boundary data
`grad_r`, and the areas all stay on r = 1.

> **Near-field band.** Shells with r − 1 < h, where h ≈ √(4π/N) is the mean
> surface point spacing, sit in the near-singular regime of the quadrature.
> That band is handled by singularity subtraction in the `potential` module
> (see below), so **there is no restriction on dr**. Before that correction
> existed the error there grew like h²/(r − 1) and reached O(10) at
> (r−1)/h ≈ 10⁻³; it is now flat across the band.
>
> Placing many shells inside r − 1 < h is still of little value — they carry
> nearly the same information — but that is an efficiency remark, not an
> accuracy one.

### Boundary integral (`potential` module)

Approximates the surface integral at every target point of the 3-D grid (direct
O(n_radial·N²) quadrature):

```
Ψ(r_k·xᵢ) = 1/(4π) Σⱼ  grad_r[j] · G(xⱼ, r_k·xᵢ) · areas[j]
```

### Singularity subtraction — when it is applied, and when it is not

The kernel has an exactly known zeroth moment. Because `G` is diagonal in
spherical harmonics with multiplier `(2l+1)/[(l+1)·r_t^(l+1)]` and
`∫P_l dS = 4πδ_l0`, only the l = 0 term survives:

```
∫_{S²} G(x_t, y) dS(y) = 4π / r_t
```

Adding and subtracting a locally constant density and evaluating its
contribution with that identity instead of the quadrature gives

```
Psi_i = 1/(4π) [ Σ_{j≠i} B_r[j]·G_ij·A_j  +  B_r[i]·( 4π/r_i − Σ_{j≠i} G_ij·A_j ) ]
```

The near-singular contributions of the two sums cancel pointwise. This is what
lifts the surface rate from O(h) to O(h²): the plain punctured quadrature of the
2/R singularity is only first order, and it is the near *neighbours*, not the
self cell, that dominate.

> **Applied when `r_t − 1 < h`**, with `h = √(4π/N)` the mean surface point
> spacing — i.e. on the source surface and through the near-field band.
> **Not applied for `r_t − 1 ≥ h`.**

The restriction is not conservatism, it is measured. Farther out the correction
*hurts*: the constant-density sum is itself poorly resolved at moderate radius
(the kernel has a peak of height `2/(r−1)` spanning only a few points), whereas
the oscillatory `B_r` of the original sum lets aliasing errors cancel. The
crossover sits at `r_t − 1 ≈ h` and scales with the grid:

| (r−1)/h | 0.5 | 1.0 | 1.5 | 2.0 |
|---|---|---|---|---|
| plain | 4.4e-3 | 3.1e-4 | 2.9e-5 | 3.0e-6 |
| subtracted | 2.0e-4 | 2.2e-4 | 2.2e-4 | 2.2e-4 |

so subtraction wins ~20× below h and loses ~10× above it.

**There is no self-interaction term.** Where subtraction is active the j = i
contribution is `(B_r[i] − B_r[i]) = 0`; where it is inactive the target is more
than `h` above the surface and never coincides with a source. The former
spherical-cap `self_potential()` is therefore gone — subtraction *replaces* an
approximation rather than adding one.

Measured effect at r = 1 (Y₄³, uniform lat-lon):

| N | before | after | gain |
|---|---|---|---|
| 800 | 6.05e-2 | 4.16e-4 | 146× |
| 3200 | 3.14e-2 | 1.14e-4 | 276× |
| 6498 | 2.23e-2 | 5.96e-5 | 374× |

(the rate approaches 2 slowly from below — 1.82 at N = 3200, 1.95 at N = 102152)

Every existing analytic case improves by 80–758×, icosahedral grids included.

The Green's function `G` in `potential_module.cpp` is the exterior Neumann
kernel for a source on the unit sphere,

```
G = Σ_l (2l+1)/(l+1) · P_l(cos γ) / r_t^(l+1)
  = 2/R − log(1 + R − r_t cos γ) + log(r_t (1 − cos γ))
  = 2/R + log( (R + r_t − 1) / (R + r_t + 1) )                ← the form used
```

with R = |x_s − x_t| and r_t = |x_t|. The three lines are algebraically
identical (verified against a direct Legendre summation), but only the last is
usable off the surface: at cos γ = 1 — a target directly above a source point,
which occurs for every target on every shell — both logarithms of the middle
form diverge and their finite difference evaluates to `inf − inf = NaN`.
Substituting s = 1 − cos γ and rationalising removes the cancellation, and
along the way eliminates the dot product entirely. The only remaining
singularity is the genuine one at R = 0, r_t = 1.

> Historical note: the middle line previously read `log((1 − cos γ)·r_s)`. The
> two agree on the surface (r_s = r_t = 1), so the surface-only solver was
> correct, but off-surface the r_s form is short by log(r_t).

### Magnetogram (`magnetogram` module)

Reads a gzipped FITS magnetogram (via `read_fits_gz`, `src/fits_utils.cpp`).
The FITS data uses a Cylindrical Equal-Area (CEA) projection — uniform in
sine-latitude — which maps 1:1 onto a `uniform_cos_theta` grid, so no
interpolation is needed. This module builds the grid at the pixel centres
(cell-centred in both directions: φ_j = (j+½)·Δφ, per CRPIX/CDELT in the
FITS header) and copies each pixel directly into `grad_r` (reversing FITS
south-to-north row order to the grid's north-to-south order). Grid dimensions
come from the FITS header.

Unless `remove_monopole false` is set, the area-weighted mean of B_r is
subtracted after loading: real magnetograms carry a small net monopole flux,
which violates the zero-net-flux assumption of the boundary-integral kernel.

The FITS reader applies `BSCALE`/`BZERO` scaling, and replaces any non-finite
pixels (NaN/Inf, common at the poles of synoptic maps) with 0, printing a
warning with the count.

### Magnetogram interpolation (`magnetogram_interp` module)

Remaps a magnetogram onto a grid that has already been built by a prior grid
module. Selected by `interp_method`:

- `bilinear` (default): bilinear interpolation in (φ, cos θ) space; periodic in
  φ, clamped in cos θ.
- `conservative`: first-order area-weighted remap that preserves total signed
  flux Σ(B_r·A); assigns each source pixel's flux to its nearest target vertex.

Like the `magnetogram` module, it subtracts the area-weighted mean of B_r
afterwards unless `remove_monopole false` is set.

### Exact potential (`exact_potential` module)

Evaluates a scalar potential directly from an analytic formula. Writes into
`state.potential`. Used to generate ground-truth reference output.

| `boundary_conditions` | Formula for `potential` |
|---|---|
| `dipole` | cos θ = z |
| `tilted_dipole` | x sin α + z cos α, α = 45° |
| `shifted_dipole` | z / D³, D = \|r − r₀\|, r₀ = (½, 0, 0) |
| `y43` | z·x(x²−3y²) / r⁵ = cos θ sin³θ cos 3φ / r⁵ |

Any other value throws (only the four above are supported).

On a 3-D grid each solution carries its analytic radial dependence: a degree-l
harmonic decays as ψ_l = Y_l / r^(l+1), so `dipole` and `tilted_dipole` (l = 1)
pick up 1/r², `y43` (l = 4) picks up 1/r⁵. `shifted_dipole` is evaluated
directly from the physical target coordinates, being harmonic everywhere outside
its source point. `state.x/y/z` are unit *directions*, so the surface formulas
are unchanged at r = 1.

### Tangential field (`tangential_field` module)

Computes the tangential components of the magnetic field B = −∇ψ from
`state.potential` by finite differences on the lat-lon grid, filling
`grad_phi` = B_φ = −(1/sin θ)∂ψ/∂φ (longitude direction) and
`grad_theta` = B_θ = −∂ψ/∂θ (co-latitude direction), consistent with the
radial convention `grad_r` = B_r = −∂ψ/∂r. The φ derivative uses a
centred difference with periodic wrap-around; the θ derivative uses a centred
difference in the interior and one-sided differences at the poles.

Supported on `uniform`, `uniform_cos_theta` and `icosahedral` (the latter via a
least-squares fit over `state.neighbors`).

> **Rejects `gauss_legendre`.** The lat-lon path hardcodes `dtheta = π/Ntheta`,
> i.e. it assumes rows equispaced in θ. Gauss-Legendre nodes are not, so the
> differences would be silently wrong rather than merely inaccurate, and the
> module raises an error instead. Use `exact_tangential_field`, or drop
> `tangential_field` from the pipeline on that grid. (Differentiating the kernel
> analytically supersedes this whole path and would remove the restriction.)
>
> Note the same assumption is only approximately true for `uniform_cos_theta`,
> whose rows are equispaced in cos θ rather than θ; its B_θ is measurably worse
> than on `uniform` for that reason.

### Exact tangential field (`exact_tangential_field` module)

Evaluates the tangential components of the magnetic field B = −∇ψ directly
from their analytic formulas, filling `grad_theta` = B_θ = −∂ψ/∂θ and
`grad_phi` = B_φ = −(1/sin θ)∂ψ/∂φ.
This matches the convention of `tangential_field`, so the result
is the ground-truth reference for comparing against the finite-difference
tangential field. Being pointwise, it is grid-agnostic (lat-lon and icosahedral
grids both work).

| `boundary_conditions` | `grad_theta` = −∂ψ/∂θ | `grad_phi` = −(1/sin θ)∂ψ/∂φ |
|---|---|---|
| `dipole` | sin θ | 0 |
| `tilted_dipole` | cos α sin θ − sin α cos θ cos φ | sin α sin φ |
| `shifted_dipole` | 3z D⁻⁵ (Δ·rθ) − D⁻³ zθ | 3z D⁻⁵ (Δ·rφ) − D⁻³ zφ |
| `y43` | sin²θ (sin²θ − 3cos²θ) cos 3φ | 3 cos θ sin²θ sin 3φ |

(α = 45°; for `shifted_dipole`, Δ = r − r₀, and rθ, rφ are the θ/φ derivatives
of the Cartesian position. The `grad_phi` column includes the 1/sin θ metric
factor.) Any other value throws (only the four above are supported).

### Example namelists

```
# Icosahedral sphere pipeline — boundary integral solver (namelists/solver/namelist_ico.txt)
icos_levels 5
grid_type icosahedral
boundary_conditions shifted_dipole
modules icos_grid boundary_conds potential output
output_file outputs/solver/results.csv
```

```
# Ground-truth exact dipole potential (namelists/exact/namelist_exact_ico.txt)
icos_levels 5
grid_type icosahedral
boundary_conditions shifted_dipole
modules icos_grid boundary_conds exact_potential output
output_file outputs/exact/exact_5.csv
```

```
# Magnetogram-driven solve (namelists/solver/namelist_magnetogram.txt)
magnetogram_file initial_data/cr2077.gz
modules magnetogram potential output
output_file outputs/solver/results_magnetogram.csv
```

```
# Field-line tracing (namelists/solver/namelist_magnetogram_fieldlines.txt)
# No potential solve needed: the tracer only uses the surface grad_r data.
magnetogram_file initial_data/cr2077.gz
modules magnetogram fieldline_trace output
fieldline_seed_mode flux
fieldline_n_seeds 128
fieldline_output_file outputs/solver/fieldlines_cr2077.csv
output_file outputs/solver/results_cr2077_surface.csv
```

---

## Field-line tracing (`fieldline_trace` module)

Traces magnetic field lines of **B = −∇Ψ** through the exterior r > 1. Instead
of interpolating a precomputed 3-D field, it evaluates B at arbitrary points by
differentiating the boundary integral with respect to the target
(`green_function_gradient` in `src/include/greens.hpp`):

```
B(x) = −1/(4π) Σ_j grad_r[j] ∇_t G(x_j, x) areas[j]
```

so the only state it needs is the surface sources `x y z areas grad_r` — it
runs directly after a grid + boundary-data module, with no `potential` solve.
In the near band r − 1 < h the same locally-constant-density singularity
subtraction as the potential solve is applied, using the exact vector moment
∫ ∇_t G dS = −(4π/r³) x anchored at the nearest source point.

Lines follow dx/ds = ±B/|B| (fixed-step RK4, arc-length parametrised), traced
in both directions from each seed and concatenated so s = 0 at the seed. A
direction stops at a footpoint (r < `fieldline_r_end`), on escape
(r > `fieldline_r_max`), on the step budget, or at a null (|B| ≈ 0); the line
status is `closed` (two footpoints), `open`, `truncated`, or `null`. Tracing
is OpenMP-parallel over lines. Each RK4 stage is one O(N) source sum, so cost
scales with N × steps × seeds — keep seed counts modest on magnetogram grids.

Output is its own CSV (`fieldline_output_file`) with one row per polyline
vertex,

```
line_id, s, x, y, z, bx, by, bz
```

plus a manifest `<stem>_lines.txt` with `line_id status n_points seed_x seed_y
seed_z` per line. Plot with:

```bash
python plot/plot_fieldlines.py outputs/solver/fieldlines_cr2077.csv \
       --surface outputs/solver/results_cr2077_surface.csv
```

Validation (dipole boundary data, `namelists/solver/namelist_fieldlines_dipole.txt`):
traced lines conserve the exact-dipole invariant L = r/sin²θ to ~1e-2 at
N = 800 falling second order to ~7e-4 at N = 51200, φ drift is machine zero,
and pointwise B matches the exact dipole with median relative error 4e-5 at
N = 51200 (also second order). The error maximum sits at the near-band edge
r − 1 ≈ h, mirroring the scalar solver's measured crossover.

---

## Output CSV

The output CSV written by `OutputModule` has one row per grid point:

```
x, y, z, area, potential, grad_r, grad_phi, grad_theta
```

Values are written in scientific notation with
`std::numeric_limits<double>::max_digits10` precision, so every double
round-trips through the CSV exactly.

**3-D runs (`n_radial > 1`)** write one CSV per shell instead, in the same
format, plus a manifest:

```
<stem>_r000.csv, <stem>_r001.csv, …    one shell each
<stem>_shells.txt                      "<k> <r_k> <file>" per line
```

`x y z` and `area` are the *physical* values at that radius (r·x and r²·area),
so every existing plotting and comparison script works on a shell file
unchanged. `grad_r grad_theta grad_phi` are surface quantities and are written
only on shell 0, zero above it — 3-D field components are not computed yet.

> Full precision matters for verification, not just tidiness. With the former
> 10 digits the printed values saturated off the surface and convergence studies
> bottomed out on print quantisation: on `gauss_legendre` the outer shells were
> reported at ~10⁻¹⁸ when most points simply printed identical strings. At full
> precision the off-surface shells resolve all the way down to genuine machine
> roundoff, ~2·10⁻¹⁷, on both grids.

---

## Adding a new module

### 1. Create the header and source

```cpp
// src/include/modules/my_module.hpp
#pragma once
#include "modules/base_module.hpp"

class MyModule : public SimModule {
public:
    void execute(const RunConfig& cfg, SimState& state) override;
};
```

```cpp
// src/modules/my_module.cpp
#include "modules/my_module.hpp"

void MyModule::execute(const RunConfig& cfg, SimState& state) {
    // read from state, write results back into state
}
```

### 2. Add to `src/CMakeLists.txt`

```cmake
add_library(PotentialFieldSolver
    ...
    modules/my_module.cpp   # <-- add this line
)
```

### 3. Register in the factory (`executables/potential_solver.cpp`)

```cpp
#include "modules/my_module.hpp"   // add include at the top

// inside make_factory():
{"my_module", [] { return std::make_unique<MyModule>(); }},
```

### 4. Use it in a namelist

```
modules icos_grid my_module output
```

### 5. Rebuild

```bash
cmake --build build
```

---

## Adding a new namelist parameter

1. Add a field with a default value to `RunConfig` in `src/include/structs.hpp`.
2. Parse it in `src/io_utils.cpp` inside the `read_namelist` function.
3. Read `cfg.my_param` inside any module that needs it.

---

## Project structure

```
.
├── CMakeLists.txt
├── config.h.in                      # version header template
├── namelists/                       # run configs, grouped by purpose
│   ├── solver/                      # namelist_ico / namelist_latlon / namelist_magnetogram
│   ├── exact/                       # ground-truth exact potential configs
│   └── tests/                       # dipole / analytical / error / tangential test configs
├── outputs/                         # solver CSV output (gitignored), mirrors namelists/
│   ├── solver/  exact/  tests/      # created automatically per run
├── src/
│   ├── include/                     # all headers
│   │   ├── structs.hpp              # RunConfig, SimState
│   │   ├── greens.hpp               # Green's function kernel + target gradient (header-only)
│   │   ├── io_utils.hpp             # namelist parser interface
│   │   ├── sphere_utils.hpp         # project_to_sphere, sphere_tri_area
│   │   ├── fits_utils.hpp           # gzipped-FITS reader (FitsImage, read_fits_gz)
│   │   └── modules/
│   │       ├── base_module.hpp              # SimModule abstract base
│   │       ├── latlon_grid_module.hpp       # lat-lon sphere grid
│   │       ├── icos_grid_module.hpp         # icosahedral sphere grid
│   │       ├── boundary_conds_module.hpp    # sets grad_r from analytic BC
│   │       ├── magnetogram_module.hpp       # FITS magnetogram → grid + grad_r
│   │       ├── magnetogram_interp_module.hpp# FITS magnetogram remap
│   │       ├── potential_module.hpp         # boundary integral solver
│   │       ├── exact_potential_module.hpp   # analytic potential (ground truth)
│   │       ├── tangential_field_module.hpp  # tangential field by finite differences
│   │       ├── fieldline_module.hpp         # RK4 field-line tracer
│   │       └── output_module.hpp            # CSV writer
│   ├── io_utils.cpp
│   ├── sphere_utils.cpp
│   ├── fits_utils.cpp
│   └── modules/                     # all implementation files
│       ├── latlon_grid_module.cpp
│       ├── icos_grid_module.cpp
│       ├── boundary_conds_module.cpp
│       ├── magnetogram_module.cpp
│       ├── magnetogram_interp_module.cpp
│       ├── potential_module.cpp
│       ├── exact_potential_module.cpp
│       ├── tangential_field_module.cpp
│       ├── fieldline_module.cpp
│       └── output_module.cpp
├── executables/
│   ├── CMakeLists.txt
│   └── potential_solver.cpp         # main: factory + pipeline loop
└── plot/                            # Python visualisation (see plot/plot.md)
```
