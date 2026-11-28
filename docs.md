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

### Tests

A dependency-free C++ suite lives in `tests/` and is wired into CTest
(`BUILD_TESTING`, ON by default):

```bash
ctest --test-dir build --output-on-failure        # all suites
ctest --test-dir build -R fields -V               # one suite
./build/tests/pfs_tests --suite greens            # run a suite directly
./build/tests/pfs_tests --list                    # list registered tests
```

Suites cover the Green's function and PFSS kernel identities, grids and
quadrature weights, namelist parsing, boundary conditions and analytic
potentials, the `potential`/`b_field` solvers against their exact references,
the PFSS outer boundary, CSV output, field-line tracing, FITS decoding,
magnetogram remapping, and end-to-end pipelines. Two extra CTest entries
(`cli_smoke`, `cli_smoke_csv`) run the real executable on a generated namelist
and validate its CSV. Tests use the repo root as their working directory (for
`grids/ico/` and `initial_data/`) and write only to temp directories and
`build/`.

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

### PFSS tracing benchmark

[`benchmark_pfss.py`](benchmark_pfss.py) compares the direct boundary-integral
tracer with pfsspy and the Fortran streamtracer backend, using identical prepared
GONG/HMI maps and ordered seed prefixes. Its `prepare`, `run`, and `report`
subcommands produce resolution-scaling and cumulative solve-once timing studies.
The direct tracer requires no separate potential solve. See
[`benchmarks/README.md`](benchmarks/README.md) for the isolated environment,
HMI acquisition, memory limits, run/resume commands, and validation protocol.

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
| `radial_grid_type` | string | `uniform` | Radial spacing: `uniform` in r, or `log` (uniform in log r, matching finite-difference PFSS meshes) |
| `source_surface_radius` | double | `0` | PFSS source surface R_ss. `0` = open kernel (ψ→0 at infinity). Requires `r_max ≤ R_ss` |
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
| `fieldline_r_max` | double | 0 (auto) | Escape radius — lines crossing it are `open`; auto = R_ss when `source_surface_radius > 0`, else 2.5 |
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
| `b_field` | `BFieldModule` | Computes all three components of **B** = −∇ψ on every shell by differentiating the boundary-integral kernel; needs no `potential` (any grid) |
| `exact_tangential_field` | `ExactTangentialFieldModule` | Sets `b_r` `b_theta` `b_phi` from the analytic solution on every shell (ground-truth reference; any grid) |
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

`gauss_legendre` is incompatible with the CEA magnetogram mapping, which
expects `uniform_cos_theta`. (It used to be incompatible with the tangential
field too; `b_field` differentiates the kernel analytically and has no such
restriction.)

### Radial grid (`radial_grid` module)

Extends the solve from the unit sphere to a stack of spherical shells. Nodes are
placed **on** the surface:

```
uniform:  r_k = 1 + k·dr,      dr   = (r_max − 1)/(n_radial − 1)
log:      r_k = exp(k·dρ),     dρ   = log(r_max)/(n_radial − 1)

k = 0 … n_radial−1
```

Both run from r = 1 to r_max. `log` is there to line up with
finite-difference PFSS codes, which mesh in log r: pfsspy's radial grid is
ρ = log r uniform on [0, log R_ss], so `r_max R_ss` with `n_radial nrho+1`
puts these shells exactly on its radial nodes (and any `n_radial` with
`n_radial − 1` dividing `nrho` lands on a subset of them, also exactly).

Either way shell 0 sits exactly at r = 1 and reproduces the surface-only solve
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
> (r−1)/h ≈ 10⁻³; it is now flat across the band. `b_field` and
> `fieldline_trace` subtract at every radius, so for them there is no band at
> all and nothing special happens at r − 1 = h.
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

> **In the `potential` module, applied when `r_t − 1 < h`**, with `h = √(4π/N)`
> the mean surface point spacing — i.e. on the source surface and through the
> near-field band. **Not applied for `r_t − 1 ≥ h`.**
>
> **This band restriction is scalar-only.** `b_field` and `fieldline_trace`
> subtract at *every* radius — see *Why the band is scalar-only* below.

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

#### Why the band is scalar-only

The table above is for **ψ**. Applying the same cutoff to **B** was a bug, and
an expensive one. The two kernels differ in the strength of their near
singularity, and therefore in what plain quadrature does to them:

| | scalar `G` | vector `∇_t G` |
|---|---|---|
| leading singularity | `2/R` | tangential part `2/R²` (Cauchy) |
| nearest-source term, no subtraction | `g·(2/h)·h² = O(h)` | `g·(2/h²)·h² = O(1)` |
| plain quadrature near `r − 1 ≈ h` | benign, converges | **does not converge** |

For B the nearest-source term does not shrink under refinement, so the plain
branch is erratic rather than merely less accurate — and the exact vector moment
`∫∇_t G dS = −(4π/r³)x` is smooth and exact at *every* radius, so the mechanism
that makes subtraction lose for ψ has no analogue. Measured (uniform,
N = 12800, PFSS R_ss = 2.5, dipole; L2 of B_r against the analytic field):

| (r−1)/h | 0.8 | 1.2 | 1.6 | 6.0 | 16.0 | 32.0 | 47.9 (= R_ss) |
|---|---|---|---|---|---|---|---|
| band-restricted | 2.7e-5 | 7.6e-3 | 1.8e-3 | 2.9e-4 | 8.9e-5 | 3.6e-5 | 2.2e-5 |
| unconditional | 2.7e-5 | **1.1e-5** | **5.9e-6** | **7.9e-6** | **7.5e-6** | **4.7e-6** | **3.0e-6** |
| gain | 1× | **700×** | 303× | 37× | 12× | 7.2× |

Subtraction is never worse anywhere in the domain, still 7× better at the source
surface 48 spacings out, and converges at O(h²) at every radius. The cutoff also
made **B discontinuous across `r = 1 + h`** — a 700× jump growing like `1/h`
with resolution, landing exactly where a pfsspy-matched radial grid puts its
first shell (`nrho = 60` → `r₁ = 1.0154` vs `1 + h = 1.0139` at N = 64800) and
where `fieldline_trace` seeds by default (`r_seed = 1 + h`).

So `use_subtraction()` in `greens.hpp` is used by `potential` alone; `eval_B`
takes no `h` argument at all.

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

### Source surface — PFSS (`source_surface_radius`)

By default the solver imposes ψ → 0 at infinity: a current-free *open* model.
Setting `source_surface_radius R_ss` closes the domain at r = R_ss with
B_θ = B_φ = 0 there — the standard PFSS boundary condition. It is a property of
the kernel, so it applies to `potential`, `b_field` and `fieldline_trace` alike;
no module list changes.

The harmonic multiplier is

```
M_l(r) = [ R_ss^(2l+1)/r^(l+1) - r^l ] / [ l + (l+1) R_ss^(2l+1) ]
psi = sum_lm B_r,lm M_l(r) Y_lm          G_ss = sum_l (2l+1) M_l(r) P_l(cos gamma)
```

which satisfies −M_l′(1) = 1 (the boundary condition), M_l(R_ss) = 0 (the
tangential field vanishes on the source surface), and M_l → 1/[(l+1)r^(l+1)] as
R_ss → ∞ (the open kernel).

**There is no elementary closed form** — R_ss^(2l+1) sits in the denominator, so
the generating-function identity behind `2/R + log(...)` does not close. What
does close is the *difference* from the open kernel, which converges
geometrically:

```
C_l(r)     = M_l(r) - 1/[(l+1) r^(l+1)]
           = -[ l + (l+1) r^(2l+1) ] / [ (l+1) r^(l+1) ( l + (l+1) R_ss^(2l+1) ) ]
G_ss(r, u) = G(r, u) + sum_{l=0}^{L} (2l+1) C_l(r) P_l(u)
```

Successive terms fall by exactly `r/R_ss²` — worst case `1/R_ss` at the top of
the domain — so `L = ceil(39/ln(R_ss²/r))` reaches double precision. At the
standard R_ss = 2.5 that is L = 22 on the surface and 43 at the source surface.

> This truncates a **smooth, geometrically convergent remainder at machine
> precision**, not the boundary data. The full-resolution magnetogram still
> enters the quadrature untruncated; L only controls how many terms of an
> analytic correction are summed. That is the distinction from spherical-
> harmonic PFSS codes, where the expansion order limits the data itself.

Two consequences keep the rest of the solver unchanged. The correction series is
analytic everywhere in 1 ≤ r ≤ R_ss, so all singular behaviour stays in the open
kernel and singularity subtraction carries over verbatim. And both exact moments
survive — only l = 0 contributes, with M₀ = 1/r − 1/R_ss:

```
integral G_ss dS       = 4*pi (1/r_t - 1/R_ss)     <- replaces 4*pi/r_t
integral grad_t G_ss dS = -(4*pi/r_t^3) x_t        <- UNCHANGED
```

The vector moment is untouched because the −1/R_ss offset differentiates away,
so `eval_B` needed no change at all.

Cost is O(L) extra flops per source-target pair, and grows as R_ss → 1.
All PFSS consumer modules (`radial_grid`, `potential`, `b_field`,
`fieldline_trace`, `exact_potential`, and `exact_tangential_field`) validate
`source_surface_radius` via `pfss_validation.hpp`, rejecting `NaN`, `R_ss ≤ 1`,
`r_max > R_ss`, and `R_ss` below ~1.08 where L would exceed the `SS_MAX_L` cap
in `greens.hpp`; physical source surfaces are 1.5 to 3.5.

#### On the source surface

`G_ss(R_ss, u) = 0` identically for every u, since M_l(R_ss) = 0 term by term.
So ψ and both tangential components are **exactly zero on the outermost shell**,
independent of the quadrature — the same kind of structural exactness as
machine-precision B_r on shell 0. Measured on `namelists/solver/namelist_pfss.txt`
(y43, N = 10082, R_ss = 2.5):

| r | \|ψ\| | \|B_r\| | \|B_φ\| | \|B_θ\| |
|---|---|---|---|---|
| 1.000 | 1.6e-1 | 8.0e-1 | 5.6e-1 | 3.8e-1 |
| 2.286 | 1.4e-3 | 7.6e-3 | 2.3e-3 | 1.6e-3 |
| 2.500 | **2.3e-18** | 5.9e-3 | **9.3e-18** | **1.1e-17** |

This doubles as a check on the truncation: were L too small, ψ at R_ss would sit
at the truncation level rather than at roundoff.

#### Accuracy

Against the analytic PFSS reference (`exact_potential` / `exact_tangential_field`
now carry the M_l scaling), y43 on `uniform`, R_ss = 2.5, relative L2:

| N | ψ (r = 1) | B (r = 1) | ψ (r = 1.375) | B (r = 1.375) |
|---|---|---|---|---|
| 800 | 2.3e-3 | 1.4e-1 | 5.7e-6 | 3.7e-5 |
| 3200 | 3.9e-4 | 6.9e-2 | 4.7e-10 | 1.2e-9 |
| 12800 | 9.2e-5 | 3.5e-2 | 1.7e-12 | 4.0e-12 |

i.e. the same ladder as the open kernel: O(h²) for the surface potential, O(h)
for the surface tangential field, superalgebraic off the surface. The correction
series is analytic and contributes no new error term. Setting
`source_surface_radius 1e6` reproduces the open solve to 3e-15 off the surface.

`shifted_dipole` is not a single harmonic about the origin and has no
closed-form PFSS solution, so both exact modules throw rather than emit a wrong
reference. Use `dipole`, `tilted_dipole` or `y43` for PFSS verification.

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
  flux Σ(B_r·A). On separable lat-lon grids (`uniform`, `uniform_cos_theta`,
  `gauss_legendre`, `magnetogram`), computes exact separable (φ, cos θ)
  cell-overlap integrals in O(N_src + N_tgt) with OpenMP — eliminating empty
  cells under refinement and preserving constant fields without cell-to-cell
  jitter. On unstructured/icosahedral grids, uses an OpenMP-parallel 3-D
  KD-tree with adaptive uniform-in-θ sub-cell splitting (exact telescoping
  cos θ weights) so polar and fine vertices are never starved.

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

### Magnetic field (`b_field` module)

Computes **all three** components of B = −∇ψ at every target of the 3-D grid by
differentiating the boundary-integral kernel with respect to the target
(`green_function_gradient` in `src/include/greens.hpp`, summed by `eval_B` in
`src/include/field_eval.hpp`, shared with the field-line tracer):

```
B(x) = −1/(4π) Σ_j grad_r[j] ∇_t G(x_j, x) areas[j]
```

It fills `state.b_r`, `state.b_theta`, `state.b_phi` (3-D, `idx3`-indexed like
`potential`), which `output` writes into the `grad_r` / `grad_phi` /
`grad_theta` CSV columns on **every** shell.

The only inputs are the surface sources `x y z areas grad_r`, so **`b_field`
replaces the potential solve rather than following it**: the pipeline

```
modules latlon_grid radial_grid boundary_conds b_field output
```

produces the radial and tangential fields with no `potential` module at all
(see `namelists/solver/namelist_bfield_direct.txt`; the potential column is
written as zero). It is also grid-agnostic — no row-spacing assumption and no
adjacency list — so it runs on `gauss_legendre` and `icosahedral` alike.

Cost is O(n_radial · N²), the same shape as the potential solve, at roughly
3–4× the per-pair work. It is OpenMP-parallel over the flattened target index.

#### On the source surface (r = 1)

Shell 0 is the delicate case, and the same locally-constant-density singularity
subtraction that `potential` uses carries over to it unchanged, for three
reasons (`b_field` applies that subtraction on every shell, not only this one —
see *Why the band is scalar-only* above):

1. The target coincides with one source, where ∇_tG is singular. That term is
   skipped; its true subtracted value (g_i − g_i)∇G is zero anyway, and it
   becomes the subtraction anchor with zero accumulated contribution.
2. The vector moment ∫∇_tG dS = −(4π/r³)x evaluates to −4πx at r = 1, which is
   the **exterior limit**. The principal value there would be −2πx; the missing
   −2π is exactly the jump in ∂ψ/∂r across the surface, so using the
   exterior-limit value returns the exterior boundary value of B with no
   separate jump term.
3. Subtraction is mandatory here rather than optional: the tangential part of
   the leading −2d/R³ singularity is a Cauchy kernel of size 2/R², divergent
   under plain quadrature, and the O(R) factor (g_j − g_i) is what tames it to
   an integrable ~1/R. That the same subtraction turns out to help at *every*
   radius is a strengthening of this argument, not a separate one.

A pleasant consequence: **B_r on shell 0 is exact to machine precision.** The
radial component of ∇_tG vanishes *identically* for a source and target both on
the unit sphere —

```
(∇_t G)·r̂ = −1/(R+2) + 1/(R+2) = 0
```

— so the whole quadrature sum drops out and B_r reduces to the moment term,
i.e. to the prescribed `grad_r`. Measured deviation is 3e-15 at N = 40898 and
does not grow with N. (On the icosahedral grid it floors at ~2e-6, which is that
grid's own deviation from the unit sphere, not a solver error.)

#### Accuracy

Off the surface the kernel is smooth and the result is essentially exact.
Relative L2 error of the full B vector, y43 on `uniform`, r_max = 2.5:

| r | (r−1)/h | N = 3200 | N = 12800 | N = 51200 |
|---|---|---|---|---|
| 1.000 | 0 | 6.9e-2 | 3.5e-2 | 1.7e-2 |
| 1.214 | 13.7 | 9.7e-7 | 1.8e-11 | 6.7e-14 |
| 1.643 | 41.0 | 3.7e-10 | 1.4e-12 | 9.2e-15 |
| 2.500 | 95.8 | 1.5e-10 | 5.8e-13 | 8.7e-15 |

> ⚠ **These four rows predate the unconditional-subtraction change and have not
> been re-measured.** Off-surface values can only improve (subtraction is never
> worse — see the gain table above), but the numbers are no longer the ones the
> code produces. They also sit in unexplained tension with a later measurement:
> dipole under PFSS on this same `uniform` grid converges at a clean **O(h²)**
> off the surface, nowhere near the superalgebraic decay tabulated here. Whether
> the difference is y43-vs-dipole or open-vs-PFSS is **open** — one open-kernel
> y43 run would settle it.

The approach to the surface is exponential in (r−1)/h — at N = 12800 the
relative error is 1.6e-4 at 2h, 1.6e-6 at 3h and 2.0e-8 at 4h. The local bump
that used to sit at exactly (r−1)/h = 1, where the subtraction band ended, is
gone: `b_field` no longer has a band.

`plots/convergence_3d_br.png` shows this for B_r across the full ladder
(N = 50 … 102152, 8 shells):

```bash
./run_convergence_3d.sh 12 outputs/convergence_data_3d uniform
python plot/plot_convergence_3d.py outputs/convergence_data_3d \
       --field grad_r --save plots/convergence_3d_br.png
```

The surface shell is drawn separately (black, dashed) because it is the only
qualitatively different case: it sits flat on the double-precision floor at all
resolutions rather than converging, for the reason above. Its slow drift from
3.5e-16 at N = 50 to 3.7e-15 at N = 102152 is roundoff accumulating over more
summands, not discretisation error. Every shell above it falls superalgebraically
and reaches roundoff by N ≈ 51200, sooner the farther out it sits.

`plots/convergence_3d_btan_offsurface.png` is the companion for the tangential
pair, with the surface dropped (`--exclude-surface`) so the off-surface decay
sets the scale instead of the O(h) surface value:

```bash
python plot/plot_convergence_3d.py outputs/convergence_data_3d \
       --field tangential --exclude-surface \
       --save plots/convergence_3d_btan_offsurface.png
```

Measured effective order in h between consecutive resolutions, per shell: it
climbs (2.5 → 6.5 → 13 → 18 at r = 1.21) as the smooth-kernel regime takes hold,
then settles onto a clean algebraic tail of ~8.0 in h, i.e. ~N⁻⁴, on **every**
shell before roundoff truncates it. The steep early climb is the spectral part;
the 8.0 tail is a fixed algebraic floor whose mechanism has not been chased
(most likely the θ quadrature rather than the kernel).

**On the surface itself the tangential components are only first order**, which
is the classical rate for a Cauchy principal-value integral under punctured
quadrature with constant-density subtraction. Against the finite-difference
`tangential_field` module this replaced (L2 of the tangential deviation, y43):

| grid | N | `b_field` | old finite differences |
|---|---|---|---|
| `uniform` | 51200 | 1.9e-2 (O(h)) | **4.8e-4 (O(h²))** |
| `uniform_cos_theta` | 51200 | **1.7e-2 (O(h))** | 1.4e-1 (does not converge) |
| `icosahedral` | 10242 | 3.9e-2 (O(h)) | **4.8e-3 (O(h^1.6))** |
| `gauss_legendre` | any | works | module raised an error |

So the trade is explicit: on grids where the finite differences were valid
(`uniform`, `icosahedral`) they were more accurate *at the surface*, but they
did not converge at all on `uniform_cos_theta`, could not run on
`gauss_legendre`, gave nothing off the surface, gave nothing for B_r, and
required the potential solve first. Recovering second-order accuracy in the
tangential surface value would need a genuinely singular quadrature (a
Duffy/polar rule, or a locally *linear* density subtraction) rather than the
constant-density subtraction used here.

### Exact magnetic field (`exact_tangential_field` module)

Evaluates all three components of B = −∇ψ from the analytic solutions, on every
shell, into the same `b_r` / `b_theta` / `b_phi` arrays with the same
conventions as `b_field` — so it is the point-by-point ground truth for it, off
the surface as well as on it. Being pointwise, it is grid-agnostic. (The name is
historical: it once supplied only the tangential pair at r = 1.)

```
B_r = −∂ψ/∂r     B_θ = −(1/r)∂ψ/∂θ     B_φ = −(1/(r sin θ))∂ψ/∂φ
```

For a degree-l harmonic ψ = Y_l/r^(l+1) every component picks up the *same*
factor r^−(l+2), so each case below is its r = 1 expression divided by r³
(l = 1) or r⁶ (l = 4):

| `boundary_conditions` | B_r (r = 1) | B_θ (r = 1) | B_φ (r = 1) |
|---|---|---|---|
| `dipole` | 2 cos θ | sin θ | 0 |
| `tilted_dipole` | 2(sin α sin θ cos φ + cos α cos θ) | cos α sin θ − sin α cos θ cos φ | sin α sin φ |
| `y43` | 5 cos θ sin³θ cos 3φ | sin²θ (sin²θ − 3cos²θ) cos 3φ | 3 cos θ sin²θ sin 3φ |

(α = 45°. The B_r column matches `boundary_conds`, which is what makes the
shell-0 check above meaningful.) `shifted_dipole` is not a single harmonic about
the origin, so no radial scaling applies: it is evaluated from the physical
target coordinates as B·e = 3z(Δ·e)/D⁵ − ẑ·e/D³ with Δ = x − r₀, D = |Δ|, and e
each of r̂, θ̂, φ̂ at the target. Any other value throws (only the four above are
supported).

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
At **every** radius the same locally-constant-density singularity subtraction as
the potential solve is applied, using the exact vector moment
∫ ∇_t G dS = −(4π/r³) x anchored at the nearest source point (held back during
the source sum rather than added and subtracted, preventing catastrophic
cancellation when a target approaches a surface vertex). Unlike the scalar
solve it is not restricted to a near band — that restriction made B
discontinuous across r = 1 + h, which is exactly the default seed radius (see
*Why the band is scalar-only*).

Lines follow dx/ds = ±B/|B| (fixed-step RK4, arc-length parametrised), traced
in both directions from each seed and concatenated so s = 0 at the seed. A
direction stops at a footpoint (r < `fieldline_r_end`), on escape
(r > `fieldline_r_max`), on the step budget, or at a null (|B| ≤ b_floor,
including identically zero fields); the line status is `closed` (two
footpoints), `open`, `truncated`, or `null`. RK4 trial stages that cross into
r < 1 project onto the unit sphere as a `footpoint` (avoiding spurious `null`
classifications), and PFSS stages crossing r > R_ss use the exact radial
continuation (R_ss/r)² B(R_ss r̂) rather than evaluating the kernel outside its
domain. Tracing is OpenMP-parallel over lines. Each RK4 stage is one O(N) source
sum, so cost scales with N × steps × seeds — keep seed counts modest on
magnetogram grids.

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

**With a source surface** the escape radius defaults to R_ss rather than
`fieldline_r_max`: above it the field is radial by construction and the kernel
is undefined, so a line reaching R_ss is open in the PFSS sense. An explicit
`fieldline_r_max` still wins but is clamped to R_ss.

Validated against the analytic PFSS dipole, whose field lines obey
`r/(2R_ss³ + r³) = K sin²θ`, so the last closed line (K = 1/(3R_ss²)) leaves the
surface at `sin²θ = 3R_ss² r / (2R_ss³ + r³)`. At R_ss = 2.5 and the seed radius
r = 1.0313 that is θ = 50.64°; the traced open/closed transition falls between
50.5° and 51.5°, i.e. within the seed spacing, and symmetrically at 129.36°.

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
only on shell 0, zero above it, *unless* `b_field` ran — that module fills all
three components on every shell (see above), and `output` writes them into the
same three columns.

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
│   │   ├── field_eval.hpp           # direct B = -grad(psi) evaluator with subtraction
│   │   ├── pfss_validation.hpp      # host-only source_surface_radius validation
│   │   ├── grid3d.hpp               # shell-major 3-D indexing helper (idx3)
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
│   │       ├── b_field_module.hpp           # B from the differentiated kernel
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
│       ├── b_field_module.cpp
│       ├── fieldline_module.cpp
│       └── output_module.cpp
├── executables/
│   ├── CMakeLists.txt
│   └── potential_solver.cpp         # main: factory + pipeline loop
├── tests/                           # CTest suite (see Building → Tests)
│   ├── test_framework.hpp           # dependency-free check/registry macros
│   ├── test_main.cpp                # runner: --suite / --list
│   ├── test_helpers.hpp             # metrics, CSV reader, synthetic FITS
│   └── test_*.cpp                   # one file per suite
└── plot/                            # Python visualisation (see plot/plot.md)
```
