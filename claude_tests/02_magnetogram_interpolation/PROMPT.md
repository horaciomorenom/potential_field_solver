# Task: remap a solar magnetogram onto the solver's grid

## Context

You are working in a C++17 potential-field / PFSS solver for the solar corona. The
repository root for this task is the `repo/` directory. Work only inside it.

The code is organised as a **module pipeline**. A plain-text *namelist* file lists a
sequence of module names; the executable looks each name up in a factory and calls
`execute(const RunConfig& cfg, SimState& state)` on it in order. Modules communicate
only through the shared `SimState` (see `src/include/structs.hpp`), which holds the grid
point coordinates `x/y/z` on the unit sphere, per-point quadrature weights `areas`, and
the field arrays `potential`, `grad_r`, `grad_phi`, `grad_theta`. The radial magnetic
field `B_r` lives in `grad_r`.

`src/include/modules/base_module.hpp` documents the five steps for adding a module.

There is already a `magnetogram` module (`src/modules/magnetogram_module.cpp`). It reads
a gzipped FITS synoptic magnetogram and *builds its own grid* whose dimensions are
exactly the FITS image dimensions, so every pixel maps one-to-one onto a grid point.
That is convenient but restrictive: it forces the solve to run at the magnetogram's
native resolution and on a lat-lon grid, so we cannot drive the solver with a
magnetogram on the icosahedral grid, or at a resolution we choose.

The test magnetogram is `initial_data/cr2077.gz` (Carrington rotation 2077,
360 longitude columns x 180 latitude rows). Like standard synoptic maps it uses a
**Cylindrical Equal-Area (CEA)** projection.

## What to implement

Add a new pipeline module, `magnetogram_interp`, that reads a gzipped FITS magnetogram
and **interpolates/remaps its `B_r` values onto a grid that already exists in
`SimState`** — i.e. onto whatever grid an earlier module (`icos_grid`, `latlon_grid`,
...) has just built. It must write the result into `state.grad_r` and must not touch the
grid geometry (`x`, `y`, `z`, `areas`, `point_count`).

The intended pipelines are:

```
modules icos_grid   magnetogram_interp potential output
modules latlon_grid magnetogram_interp potential output
```

Two remap methods must be available, selected from the namelist by a new key
`interp_method`:

1. `bilinear` — smooth pointwise interpolation of the source map evaluated at each
   target grid point. Use this as the default when the key is absent.
2. `conservative` — an area-weighted / flux-conserving remap. This is the one we need
   for physics runs: a PFSS solve is only well-posed if the surface flux budget of the
   input map is preserved, so `sum_i B_r(i) * area(i)` on the target grid must equal the
   same sum over the source magnetogram **to floating-point round-off**, not merely
   approximately.

Things a solar physicist would expect you to get right:

- CEA means the map's rows are equally spaced in **sin(latitude)**, *not* in latitude or
  colatitude. Equivalently the rows are uniform in cos(colatitude), and every source
  pixel subtends the **same solid angle**. Treating the map as uniform in latitude is a
  physically wrong remap and will be graded as a failure.
- Pixel values are cell *averages*, so the sample locations are pixel **centres**, not
  pixel edges/corners.
- Longitude is **periodic**: a target point near Carrington longitude 0/360 must
  interpolate across the seam, not clamp at it.
- Latitude is not periodic; the map's first and last rows are the polar-most rows and
  target points beyond their centres must be handled sensibly rather than reading out of
  bounds.
- Check the row ordering convention of the FITS data against the existing
  `magnetogram_module.cpp`, which already gets this right.

Also note that the FITS/gzip reading logic currently lives entirely inside
`magnetogram_module.cpp` as file-static helpers. Your new module needs the same
functionality; do not leave the project with two copies of it.

## Namelist

Add support for the `interp_method` key (values `bilinear`, `conservative`) to the
namelist parser and the config struct. An unrecognised value should be a clear error
rather than a silent fallback. Register the new module under the name
`magnetogram_interp`. Document the new key alongside the others in `docs.md`.

## Build and run

```bash
cd repo
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release   # build/ already configured
cmake --build build -j4
./build/executables/potential_solver <namelist.txt>
```

Requires a C++17 compiler and zlib (already found by CMake). Namelist paths are resolved
relative to the current working directory.

An existing working reference run:

```bash
cd repo
./build/executables/potential_solver namelist_magnetogram.txt
# writes results_magnetogram.csv: 64800 rows, columns
# x,y,z,area,potential,grad_r,grad_phi,grad_theta
```

You may add your own namelist files for the new pipelines.

## Acceptance criteria

1. The project builds cleanly with no new warnings-as-errors, and the existing
   `magnetogram` pipeline still produces byte-identical output to before your change.
2. `modules icos_grid magnetogram_interp output` runs with `interp_method bilinear` and
   with `interp_method conservative`, on both the icosahedral grid (`icos_levels 5`,
   2562 points) and the lat-lon grid.
3. The interpolated `grad_r` field is physically sensible: same sign pattern and
   comparable magnitudes to the native-resolution `magnetogram` run, no NaNs, no zeros
   where the source map is non-zero.
4. **Flux conservation.** With `interp_method conservative`, the area-weighted signed
   flux `sum_i grad_r[i] * area[i]` computed from the output CSV must match the same
   quantity computed from the native `magnetogram` run to relative error `< 1e-9`. This
   must hold on both the icosahedral and the lat-lon target grid, and it must hold even
   though the target grid's `area` values do not sum to exactly `4*pi`.
   With `interp_method bilinear` this error is expected to be large (percent level) —
   that contrast is the point of having both methods.
5. No modification to the physics of any existing module.
