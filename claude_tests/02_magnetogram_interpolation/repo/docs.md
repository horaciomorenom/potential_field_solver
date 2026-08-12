# potential_field_solver

A minimal C++ simulation framework for potential-field problems on structured and spherical grids. Modelled after [fast-sphere-sums](https://github.com/cygnari/fast-sphere-sums).

## Building

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

Requires a C++17 compiler. No external dependencies.

The executable is placed at `build/executables/potential_solver`.

---

## Running

```bash
./build/executables/potential_solver              # uses namelist.txt in cwd
./build/executables/potential_solver my_run.txt   # explicit config file
```

---

## Configuration — `namelist.txt`

Every run is controlled by a plain-text namelist. Lines starting with `#` are comments.

| Key | Type | Default | Description |
|---|---|---|---|
| `point_count` | int | 256 | Grid points for the uniform 1D grid |
| `grid_type` | string | `uniform` | Grid type (`uniform` \| `icosahedral`) |
| `icos_levels` | int | 3 | Icosahedral refinement levels (see below) |
| `initial_conditions` | string | `dipole` | Initial condition type (see below) |
| `tolerance` | double | 1e-6 | Solver convergence tolerance |
| `max_iterations` | int | 1000 | Maximum solver iterations |
| `write_output` | bool | true | Write results CSV |
| `output_file` | string | `results.csv` | Output file path |
| `modules` | list | — | Pipeline stages, space-separated, in execution order |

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

### `RunConfig`  (`src/structs.hpp`)

Immutable view of the namelist. Every module receives a `const RunConfig&` — it can read parameters but not change them.

### `SimState`  (`src/structs.hpp`)

Mutable state passed by reference through the whole pipeline. Each module reads whatever it needs and writes whatever it produces.

```cpp
struct SimState {
    // Grid coordinates (z == 0 for planar grids)
    std::vector<double> x, y, z;

    // Quadrature weights (sphere areas, line spacings, …)
    std::vector<double> areas;

    // Field arrays
    std::vector<double> potential;   // scalar potential ψ
    std::vector<double> grad_r;      // radial component of grad(ψ)      — normal derivative ∂ψ/∂n
    std::vector<double> grad_phi;    // azimuthal component of grad(ψ)   — longitude direction
    std::vector<double> grad_theta;  // polar component of grad(ψ)        — co-latitude direction

    int    point_count    = 0;
    double solve_residual = 0.0;
};
```

---

## Built-in modules

| Name | Class | What it does |
|---|---|---|
| `grid` | `GridModule` | Uniform 1D grid on [0, 2π], fills `x`, `areas` |
| `icos_grid` | `IcosGridModule` | Icosahedral grid on the unit sphere, fills `x y z areas` |
| `initial_conds` | `InitialCondsModule` | Sets `grad_r` from an analytic initial condition (see below) |
| `potential` | `PotentialModule` | Evaluates the boundary integral Ψ = 1/(4π) ∬ (∂Ψ/∂n) G dS via direct quadrature |
| `exact_potential` | `ExactPotentialModule` | Sets `potential` from the analytic dipole formula (ground-truth reference) |
| `gradient` | `GradientModule` | Central-difference gradient → `grad_r` (1D grids only) |
| `output` | `OutputModule` | Writes all fields to CSV |

### Initial conditions (`initial_conditions` key)

Set by `InitialCondsModule`. All conditions set `grad_r` = the radial component of the magnetic field B_r = −∂ψ/∂r.

| Value | Formula for `grad_r` |
|---|---|
| `dipole` | 2 cos θ = 2z |
| `tilted_dipole` | 2(x sin α + z cos α), α = 45° from +z toward +x |
| `uniform` | 1 |
| `gaussian` | exp(−8(1−z)), blob at north pole |
| `sh43` | x(x²−3y²)z — real spherical harmonic Y₄³ |
| `rh4` | (2π/7) sin λ + 30 sin λ cos⁴λ cos(4φ) — Rossby–Haurwitz wave 4 |

### Boundary integral (`potential` module)

Approximates the surface integral at each grid vertex i:

```
Ψ(xᵢ) = 1/(4π) Σⱼ  grad_r[j] · G(xⱼ, xᵢ) · areas[j]
```

The Green's function `G` is a stub in `potential_module.cpp` — replace `green_function()` with the actual kernel.

### Exact potential (`exact_potential` module)

Evaluates the dipole scalar potential directly from:

```
ψ(r) = (m · r) / (4π r³)
```

on the unit sphere (r = 1, |m|/4π = 1). Writes into `state.potential`. Used to generate ground-truth reference output (`results_exact.csv`).

| `initial_conditions` | Formula for `potential` |
|---|---|
| `dipole` | cos θ = z |
| `tilted_dipole` | x sin α + z cos α, α = 45° |

### Example namelists

```
# Icosahedral sphere pipeline — boundary integral solver
icos_levels 5
initial_conditions dipole
modules icos_grid initial_conds potential output
```

```
# Ground-truth exact dipole potential
icos_levels 5
initial_conditions dipole
modules icos_grid initial_conds exact_potential output
output_file results_exact.csv
```

---

## Output CSV

The output CSV written by `OutputModule` has one row per grid point:

```
x, y, z, area, potential, grad_r, grad_phi, grad_theta
```

---

## Adding a new module

### 1. Create the header and source

```cpp
// src/modules/my_module.hpp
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

### 4. Use it in `namelist.txt`

```
modules icos_grid my_module output
```

### 5. Rebuild

```bash
cmake --build build
```

---

## Adding a new namelist parameter

1. Add a field with a default value to `RunConfig` in `src/structs.hpp`.
2. Parse it in `io_utils.cpp` inside the `read_namelist` function.
3. Read `cfg.my_param` inside any module that needs it.

---

## Project structure

```
.
├── CMakeLists.txt
├── config.h.in                      # version header template
├── namelist.txt                     # default runtime config (boundary integral pipeline)
├── namelist_exact.txt               # ground-truth exact dipole pipeline
├── src/
│   ├── include/                     # all headers
│   │   ├── structs.hpp              # RunConfig, SimState
│   │   ├── io_utils.hpp             # namelist parser interface
│   │   ├── sphere_utils.hpp         # project_to_sphere, sphere_tri_area
│   │   └── modules/
│   │       ├── base_module.hpp      # SimModule abstract base
│   │       ├── grid_module.hpp      # uniform 1D grid
│   │       ├── icos_grid_module.hpp # icosahedral sphere grid
│   │       ├── initial_conds_module.hpp   # sets grad_r from analytic IC
│   │       ├── potential_module.hpp       # boundary integral solver
│   │       ├── exact_potential_module.hpp # analytic dipole potential (ground truth)
│   │       ├── gradient_module.hpp        # finite-difference gradient (1D)
│   │       └── output_module.hpp          # CSV writer
│   ├── io_utils.cpp
│   ├── sphere_utils.cpp
│   └── modules/                     # all implementation files
│       ├── grid_module.cpp
│       ├── icos_grid_module.cpp
│       ├── initial_conds_module.cpp
│       ├── potential_module.cpp
│       ├── exact_potential_module.cpp
│       ├── gradient_module.cpp
│       └── output_module.cpp
├── executables/
│   ├── CMakeLists.txt
│   └── potential_solver.cpp         # main: factory + pipeline loop
└── plot/                            # Python visualisation (see plot/plot.md)
```
