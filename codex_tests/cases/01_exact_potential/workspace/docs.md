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
| `grid_type` | string | `uniform` | Grid type (`uniform`) |
| `icos_levels` | int | 3 | Icosahedral refinement levels (see below) |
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
    std::vector<double> potential;  // scalar potential φ
    std::vector<double> grad_x;     // ∂φ/∂x
    std::vector<double> grad_y;     // ∂φ/∂y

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
| `potential` | `PotentialModule` | Placeholder kernel: φ(x) = sin(x) |
| `gradient` | `GradientModule` | Central-difference gradient → `grad_x` |
| `output` | `OutputModule` | Writes all fields to CSV |

### Example namelists

```
# 1D uniform pipeline
modules grid potential gradient output
```

```
# Icosahedral sphere pipeline
icos_levels 4
modules icos_grid potential output
```

---

## Output CSV

The output CSV written by `OutputModule` has one row per grid point:

```
x, y, z, area, potential, grad_x, grad_y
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
├── config.h.in                  # version header template
├── namelist.txt                 # default runtime config
├── src/
│   ├── structs.hpp              # RunConfig, SimState
│   ├── io_utils.hpp/cpp         # namelist parser
│   ├── sphere_utils.hpp/cpp     # project_to_sphere, sphere_tri_area
│   └── modules/
│       ├── base_module.hpp      # SimModule abstract base
│       ├── grid_module.*        # uniform 1D grid
│       ├── icos_grid_module.*   # icosahedral sphere grid
│       ├── potential_module.*   # placeholder solver kernel
│       ├── gradient_module.*    # finite-difference gradient
│       └── output_module.*      # CSV writer
├── executables/
│   ├── CMakeLists.txt
│   └── potential_solver.cpp     # main: factory + pipeline loop
└── plot/                        # Python visualisation (see plot/plot.md)
```
