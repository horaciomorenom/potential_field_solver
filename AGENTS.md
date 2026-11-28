# AGENTS.md

This file provides essential guidance for agents working with the potential_field_solver repository. It answers: "Would an agent likely miss this without help?"

## Build Process
- Use `cmake -S . -B build -DCMAKE_BUILD_TYPE=Release` then `cmake --build build`
- Executable location: `build/executables/potential_solver`
- Requires C++17 compiler and zlib library

## Tests
- Dependency-free C++ suite under `tests/`, wired into CTest (`BUILD_TESTING`, ON by default).
- Run everything: `ctest --test-dir build --output-on-failure`
- One CTest entry per suite, e.g. `ctest --test-dir build -R fields -V`
- Run a suite directly: `./build/tests/pfs_tests --suite greens`; list tests with `--list`
- Suites: `greens`, `sphere_utils`, `io`, `grids`, `boundary`, `fields`, `output`,
  `fieldline`, `fits`, `magnetogram`, `integration`, plus CLI smoke tests
  (`cli_smoke`, `cli_smoke_csv`) that run the real executable end to end.
- Tests are run with CWD = repo root (icosahedral grids and `initial_data/` are
  found relative to it) and write only to temp dirs and `build/`.
- The harness (`tests/test_framework.hpp`) has no `assert()`; use `PFS_CHECK*`
  macros so checks survive the Release `-DNDEBUG` build.

## Running the Solver
- Run from the repo root: `./build/executables/potential_solver namelists/solver/namelist_ico.txt`
  (paths in the namelists are relative to the working directory).
- No default `namelist.txt` — must specify one of the provided examples, grouped
  under `namelists/`:
  - `namelists/solver/namelist_ico.txt`
  - `namelists/solver/namelist_latlon.txt`
  - `namelists/solver/namelist_magnetogram.txt`
  - `namelists/exact/namelist_exact_ico.txt`
  - `namelists/exact/namelist_exact_latlon.txt`
  - `namelists/tests/` — dipole / analytical / error / b_field test configs
- Solver CSV output goes to `outputs/<category>/` (gitignored, created automatically).

## Key Files
- Main documentation: `docs.md`
- Configuration files: `namelists/solver/`, `namelists/exact/`, `namelists/tests/`
- Build directory: `build/` (contains artifacts and cache)

## Agent Permissions
The agent needs permissions to:
- Read Python plotting scripts in `plot/`
- Execute the solver with specific inputs
- Access build artifacts and temporary files in `/private/tmp/pfs_check/**`

## Pipeline Architecture
- The pipeline is a linear sequence of modules defined by the `modules` key in namelist
- Modules execute in order: grid creation → boundary conditions → solve → output
- Built-in modules include: `latlon_grid`, `icos_grid`, `boundary_conds`, `magnetogram`, `potential`, `exact_potential`, `output`

## Configuration Parameters
- `point_count`: Target grid points (for lat-lon grids)
- `grid_type`: Grid type — meaning depends on the grid module
- `icos_levels`: Icosahedral refinement levels (10 × 4^(levels−1) + 2 points)
- `boundary_conditions`: Boundary condition type (`dipole`, `tilted_dipole`, `shifted_dipole`, `y43`)
- `tolerance`: Solver convergence tolerance
- `max_iterations`: Maximum solver iterations
- `magnetogram_file`: Path to gzipped FITS magnetogram
- `interp_method`: Magnetogram remap method (`bilinear` | `conservative`)
- `remove_monopole`: Boolean, subtracts area-weighted mean B_r after loading a magnetogram
- `source_surface_radius`: PFSS source surface R_ss (0 = open kernel, psi -> 0 at infinity). Requires `r_max <= R_ss`

## Adding New Modules
1. Create header and source files in `/src/include/modules/` and `/src/modules/`
2. Add to `src/CMakeLists.txt`
3. Register in factory (`executables/potential_solver.cpp`)
4. Rebuild with `cmake --build build`

## Adding New Parameters
1. Add field with default value to `RunConfig` in `src/include/structs.hpp`
2. Parse it in `src/io_utils.cpp` inside the `read_namelist` function
3. Read `cfg.my_param` inside any module that needs it

## Special Considerations
- Magnetogram files must be gzipped FITS format with Cylindrical Equal-Area (CEA) projection
- FITS reader applies BSCALE/BZERO scaling and replaces non-finite pixels with 0
- The solver assumes zero net signed flux when subtracting monopole component
- The default kernel is the OPEN exterior Neumann kernel (psi -> 0 at infinity), not PFSS. Set `source_surface_radius` for a source surface; it is a property of the kernel, so `potential`, `b_field` and `fieldline_trace` all pick it up with no module-list change
- `shifted_dipole` has no closed-form PFSS solution, so `exact_potential` and `exact_tangential_field` throw when it is combined with `source_surface_radius`
