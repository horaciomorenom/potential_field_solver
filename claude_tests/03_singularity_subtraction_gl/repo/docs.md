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
| `modules` | list | — | Pipeline stages, space-separated, in execution order |

> Note: keys that are not recognised by the parser (e.g. `integration_method`,
> still present in some example namelists) are silently ignored — see
> `read_namelist` in `src/io_utils.cpp` for the authoritative key list.

**`grid_type` meaning is module-dependent:**

| Grid module | Accepted `grid_type` values |
|---|---|
| `latlon_grid` | `uniform` (uniform in θ) \| `uniform_cos_theta` (equal-area) |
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
| `tangential_field` | `TangentialFieldModule` | Computes the tangential field components `grad_phi` `grad_theta` from `potential` by finite differences (lat-lon grids only) |
| `exact_tangential_field` | `ExactTangentialFieldModule` | Sets `grad_phi` `grad_theta` from analytic derivatives of the potential (ground-truth reference; any grid) |
| `output` | `OutputModule` | Writes all fields to CSV |

### Boundary conditions (`boundary_conditions` key)

Set by `BoundaryCondsModule`. All conditions set `grad_r` = the radial component of the magnetic field B_r = −∂ψ/∂r on the unit sphere.

| Value | Formula for `grad_r` |
|---|---|
| `dipole` | 2 cos θ = 2z |
| `tilted_dipole` | 2(x sin α + z cos α), α = 45° from +z toward +x |
| `shifted_dipole` | source at r₀ = (½, 0, 0), m = ẑ:  z·(3x·dx + 3y² − D² + 3z²)/D⁵, dx = x−½, D = \|r−r₀\| |
| `y43` | 5·z·x(x²−3y²) — radial field of the real spherical harmonic Y₄³ (B_r = (l+1)Y, l = 4) |

Any other value throws `Unknown boundary_conditions`.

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

> **Near-field caveat — this one bites.** For 0 < r − 1 ≪ h, where h ≈ √(4π/N)
> is the mean surface point spacing, the quadrature is in the near-singular
> regime: the 2/R term is dominated by the single nearest source and the error
> grows like h²/(r − 1). Measured on the Y₄³ case at N = 2048 (h = 0.078):
>
> | (r−1)/h | 0.001 | 0.01 | 0.26 | 1.0 | 2.0 |
> |---|---|---|---|---|---|
> | L2 error | 1.0·10⁰¹ | 1.3·10⁰⁰ | 2.1·10⁻² | 2.8·10⁻⁴ | 2.5·10⁻⁶ |
>
> For reference the error *on* the surface (r = 1, where the self-term is
> analytic) is 3.9·10⁻². So a shell placed just above the surface can be
> hundreds of times worse than the surface itself, while one at r − 1 ≳ h is
> orders of magnitude better. Keep dr ≳ h; the module prints a warning
> otherwise. Resolving the near field properly needs a near-singular quadrature
> rule, which is not implemented.

### Boundary integral (`potential` module)

Approximates the surface integral at every target point of the 3-D grid (direct
O(n_radial·N²) quadrature):

```
Ψ(r_k·xᵢ) = 1/(4π) Σⱼ  grad_r[j] · G(xⱼ, r_k·xᵢ) · areas[j]
```

On shell 0 the singular j = i term is replaced by the analytic self-interaction
`self_potential()`; on shells above the surface the kernel is bounded
(R ≥ r_t − 1 > 0) and no self term is needed.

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

Lat-lon grids only: it throws if `icos_grid` is in the modules list, or if
`grid_type` is anything other than `uniform` or `uniform_cos_theta`.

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

---

## Output CSV

The output CSV written by `OutputModule` has one row per grid point:

```
x, y, z, area, potential, grad_r, grad_phi, grad_theta
```

Values are written in scientific notation with 10 significant digits.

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

> The 10-significant-digit precision is a real floor for off-surface
> verification: at r = 2.5 the potential is ~3·10⁻³, so the printed resolution
> is ~10⁻¹³, which is where the convergence study bottoms out.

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
│       └── output_module.cpp
├── executables/
│   ├── CMakeLists.txt
│   └── potential_solver.cpp         # main: factory + pipeline loop
└── plot/                            # Python visualisation (see plot/plot.md)
```
