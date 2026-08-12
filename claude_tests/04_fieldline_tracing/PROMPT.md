# Task: add magnetic field-line tracing to the potential-field solver

## Working directory

All work happens in `repo/` (a C++17 solar potential-field solver with a Python
plotting library). Run every command from the repo root.

Build:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

Run:

```bash
./build/executables/potential_solver namelists/solver/namelist_unif_dipole.txt
```

Paths inside namelists are relative to the working directory, so always launch
from the repo root. CSV output lands under `outputs/<category>/`, which is
gitignored and created automatically.

## Orientation

Read these first — do not assume the architecture, it is documented:

- `AGENTS.md` — build/run, pipeline architecture, and the exact recipes for
  "Adding New Modules" and "Adding New Parameters".
- `docs.md` — the full reference: namelist keys, the module table, the
  `SimState` / `RunConfig` contract, the Green's-function boundary integral and
  its near-surface singularity subtraction, and the output CSV formats.
- `plot/plot.md` — how the Python plotting CLIs are invoked and what shared
  helpers (`plot/loader.py`, `plot/cli.py`, `plot/sphere_plot.py`,
  `plot/style.py`) already exist.

In short: a run is a linear pipeline of modules named by the `modules` key of a
plain-text namelist. Each module reads `RunConfig` and mutates `SimState`. The
surface grid modules fill `x y z areas`, the boundary-condition and magnetogram
modules fill `grad_r` (the radial field B_r on the unit sphere), and the
`potential` module evaluates the exterior boundary integral for Psi.

## What to build

Add a new pipeline module, registered under the name **`fieldline_trace`**,
that traces magnetic field lines of **B = -grad(Psi)** through the exterior
region r > 1, plus a matching Python plotting script.

Requirements:

1. **Analytic field evaluation.** The tracer must evaluate B at arbitrary
   points in r > 1 by differentiating the boundary-integral kernel with respect
   to the evaluation point — i.e. the same Green's-function formulation the
   `potential` module uses, differentiated analytically. It must **not** work by
   finite-differencing a potential sampled on a 3-D grid, and must not
   interpolate a precomputed field. Consequently the module needs only the
   surface sources (`x y z areas grad_r`) and must run **without** a `potential`
   solve in the pipeline, e.g.

   ```
   modules latlon_grid boundary_conds fieldline_trace
   ```

   The kernel is currently private to the potential module. Share it rather
   than duplicating it, and make sure the existing solver's numerical output is
   unchanged by whatever refactor you do. The near-surface treatment that the
   potential solve applies to the kernel has an analogue for the differentiated
   kernel; think about whether the tracer needs it and say what you concluded.

2. **Integration.** Fixed-step **RK4**, integrated in **arc length** (the step
   is a distance in space, independent of the local field strength). Each seed
   produces one field line traced in **both** directions along B and joined into
   a single ordered polyline, so a line is complete from footpoint to footpoint
   rather than half a line.

3. **Seeding.** Two modes:
   - `grid` — a uniform theta x phi lattice of seeds at a fixed radius;
   - `flux` — seeds placed above the surface points with the strongest |B_r|
     (i.e. over active regions), for magnetogram runs.

   Seeds sit slightly above r = 1; the kernel is singular for a target
   coincident with a source on the surface.

4. **Termination and classification.** Each traced direction must stop on a
   well-defined condition, and every line must be labelled with a status that
   distinguishes at least **closed** (both ends return to the surface) from
   **open** (escapes to a large radius). Also handle the degenerate cases: a
   step budget so nothing runs forever, and a null point where |B| collapses.
   Classification must be based on the geometry of the termination, not on how
   many steps a line happened to take.

5. **Namelist knobs.** Expose, with sensible defaults, at least:

   | knob | meaning |
   |---|---|
   | seed mode | `grid` or `flux` |
   | seed counts | rows x columns for `grid`; number of seeds for `flux` |
   | seed radius | radius at which seeds are placed |
   | step | RK4 arc-length step |
   | footpoint radius | radius below which a direction has hit the surface |
   | escape radius | radius above which a line counts as open |
   | max steps | per-direction step budget |
   | output file | path of the field-line CSV |

   The three lengths (seed radius, step, footpoint radius) should have an
   **auto** default derived from the mean surface point spacing
   `h = sqrt(4*pi/N)` with `N` the number of surface points, so the defaults
   scale with resolution instead of being hard-coded. Document the auto values
   you chose. Follow the repo's own conventions for adding namelist keys.

6. **Output.** The module writes its own CSV (not the shared results CSV),
   containing the traced polylines: one row per vertex, with a line identifier,
   the position, and the field there, in an order and format from which a
   downstream script can reconstruct each polyline unambiguously. Per-line
   metadata that does not fit the per-vertex table (status, seed, vertex count)
   should be carried alongside — look at how `output_module` handles its
   companion manifest for the house style.

7. **Namelists.** Add two runnable examples under `namelists/solver/`: a dipole
   validation case, and a CR2077 magnetogram case using `initial_data/cr2077.gz`
   with flux seeding. Keep the magnetogram seed count modest — every RK4 stage
   is an O(N) sum over all surface sources.

8. **Plotting.** Add `plot/plot_fieldlines.py`, a CLI in the style of the
   existing scripts (`--save` support via `plot/cli.py`, shared style), that
   reads the field-line CSV and renders the lines in 3-D over the source
   sphere, visually distinguishing open from closed lines. Optionally underlay
   the surface B_r from a solver results CSV. Register it in `plot/plot.md`.

9. **Docs.** Update `docs.md`: the namelist key table, the module table, an
   example namelist, and a short section describing the module, its output
   format, and the validation result you measured.

Keep the module OpenMP-friendly in the way the rest of the codebase is (see
`openmp_guide.md`) — lines are independent.

## Acceptance criteria

The dipole boundary condition (`boundary_conditions dipole`) has an exact
exterior solution whose field lines are meridional (phi = const) and satisfy

```
r = L sin^2(theta)
```

for a per-line constant L. So, for a dipole run:

- Every traced line must conserve `L = r / sin^2(theta)` along its length to a
  small relative drift, and that drift must **decrease with grid refinement**.
- The azimuthal drift along a line must be at round-off level.
- Lines whose apex L stays below the escape radius must be classified
  **closed**, and must actually return to the surface at both ends; lines with
  L above it must be classified **open**. The classification must agree with
  that analytic criterion for every line.
- Nothing may diverge, stall, or produce NaN/Inf: no infinite loops, no vertex
  at absurd radius, all finite numbers in the CSV.

For the CR2077 magnetogram case, the run must complete in reasonable time and
produce a plot in which lines emanate from the strong-flux regions, closed
loops connect opposite polarities, and open lines leave the domain — with no
lines passing through the solar surface.

Report the numbers you measured (drift at two resolutions, open/closed counts)
in your final summary, and state the commands you ran.
