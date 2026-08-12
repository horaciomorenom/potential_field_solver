# Task: add an analytic exact-potential module

The solver can generate aligned and tilted dipole boundary data and can
reconstruct a scalar potential numerically, but it has no independent analytic
potential module for validation.

Implement a new pipeline module named `exact_potential`.

Requirements:

- For `initial_conditions dipole`, set the potential at every unit-sphere grid
  point to `z`.
- For `initial_conditions tilted_dipole`, use a 15 degree tilt in the x-z plane:
  `potential = x*sin(15 degrees) + z*cos(15 degrees)`.
- Reject unsupported initial conditions with a clear `std::runtime_error`.
- Follow the existing `SimModule` structure and safely handle an empty state.
- Add the source to the library build and register `exact_potential` in the
  executable's module factory.
- Add `namelist_exact.txt` demonstrating this pipeline:
  `icos_grid -> initial_conds -> exact_potential -> output`.
- Do not change the formulas used to generate `grad_r` boundary data.

Build with:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

Demonstrate that both dipole modes produce the analytic values and that an
unsupported mode fails rather than silently producing a result.

