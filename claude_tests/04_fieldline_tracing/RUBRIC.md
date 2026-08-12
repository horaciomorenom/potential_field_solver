# Rubric — 04_fieldline_tracing

Reference: commit `2107ed0` "Add magnetic field-line tracing (fieldline_trace
module)", 833 insertions / 58 deletions over 13 files
(`solution/reference.patch`).

---

## (a) What the reference implementation does

**Files.** New: `src/include/greens.hpp`, `src/include/modules/fieldline_module.hpp`,
`src/modules/fieldline_module.cpp`, `plot/plot_fieldlines.py`,
`namelists/solver/namelist_fieldlines_dipole.txt`,
`namelists/solver/namelist_magnetogram_fieldlines.txt`. Modified:
`src/include/structs.hpp` (config fields), `src/io_utils.cpp` (parsing),
`src/CMakeLists.txt`, `executables/potential_solver.cpp` (factory entry),
`src/modules/potential_module.cpp` (kernel moved out), `docs.md`, `plot/plot.md`.

**Kernel refactor.** The Green's function was a `static` function inside
`potential_module.cpp`. It is moved *verbatim* into a header-only
`src/include/greens.hpp` (together with the near-band predicate
`use_subtraction(rt, h)`), so the tracer and the solver share one kernel. The
commit message records that the solver's output was verified byte-identical
after the move.

**Analytic target gradient — the central insight.** `greens.hpp` gains
`green_function_gradient`, the gradient of

```
G = 2/R + ln((R + r_t - 1)/(R + r_t + 1))
```

with respect to the *target* point (`d = x_t - x_s`, `A = R + r_t`):

```
grad_t G = (-2/R^3 + c/R) d + (c/r_t) x_t ,   c = 2/(A^2 - 1)
```

so that

```
B(x) = -(1/4pi) * sum_j grad_r[j] * grad_t G(x_j, x) * areas[j]
```

is evaluated **exactly at any point** in r > 1 from the surface data alone. No
3-D potential grid, no finite differencing, no interpolation — and therefore no
dependence on the `potential` module: the tracer runs after any
grid + boundary-data pair.

**Singularity subtraction off the surface.** Inside the near band
`r_t - 1 < h`, `h = sqrt(4*pi/N)`, the same locally-constant-density
subtraction as the scalar solve is applied, using the *exact vector moment*

```
integral_{S^2} grad_t G(y, x_t) dS(y) = -(4*pi/r_t^3) x_t
```

(the derivative of the known scalar moment `4*pi/r_t`), anchored at the nearest
source point `i*` found inside the same O(N) loop. The `i*` contribution is
removed from both accumulators so it cancels exactly in floating point. Outside
the band the subtraction is skipped, matching the measured crossover documented
for the scalar solve.

**Integrator.** Fixed-step RK4 on

```
dx/ds = ± B/|B|
```

i.e. **arc-length parametrised**: each RK4 stage renormalises B, so the step is
a geometric distance and the sampling of a line does not depend on field
strength (a raw `dx/dt = B` integration crawls where the field is weak and
overshoots where it is strong). Each seed is traced in **both** directions; the
backward half is reversed and concatenated with the seed vertex (s = 0) and the
forward half, giving a single ordered polyline with monotone arc length.

**Termination and classification.** Per direction the trace stops at a
footpoint (`r < r_end`), on escape (`r > r_max`), on the step budget, or at a
null (`|B| < 1e-14 * max|B_r|`). The line status is derived from the *pair* of
stop reasons: `closed` (footpoint + footpoint), `open` (either escaped), `null`,
else `truncated`. `eval_B` also returns B = 0 for `r_t <= 1`, converting a
hand-tuned step that undershoots the surface into a reported `null` instead of
NaNs.

**Auto-scaled defaults.** All three lengths are tied to the mean surface
spacing `h = sqrt(4*pi/N)`: seed radius `1 + h`, step `0.25 h`, footpoint
radius `1 + 0.5 h` (a namelist value of 0 means "auto"). Seeding at `1 + h`
keeps seeds off the singular surface and outside the worst of the near band;
the footpoint radius sits below the seed radius so a line can actually
terminate.

**Seeding.** `grid` mode uses cell-centred colatitudes `theta_i = pi(i+0.5)/n`
so no seed lands exactly on a pole; `flux` mode sorts surface points by
`|grad_r| * area` descending and seeds radially above the top `n`.

**Robustness.** A net-monopole check on `grad_r` warns (does not fail) that
every line would otherwise be spuriously open. Missing grid / missing `grad_r`
raise clear errors naming the modules to run first. `#pragma omp parallel for
schedule(dynamic)` over lines, since line lengths vary widely.

**Output.** `line_id,s,x,y,z,bx,by,bz`, one row per vertex, lines contiguous and
ordered — groupable by `line_id` into polylines. A companion
`<stem>_lines.txt` manifest carries `line_id status n_points seed_x seed_y
seed_z`, mirroring the `_shells.txt` pattern of `output_module`.

**Plotting.** `plot/plot_fieldlines.py` loads CSV + manifest, colours by
`status | bmag | line`, optionally scatters the surface `grad_r` underlay, and
solves a real matplotlib problem: the 3-D renderer depth-sorts *whole artists*,
so a line whose mean depth is behind the sphere would be hidden even where it
passes in front. It sets `computed_zorder = False` and NaN-masks per-vertex
occluded points, recomputing on rotation events.

**Validated result** (dipole): invariant `L = r/sin^2(theta)` drifts 2.3e-2 at
N = 800 down to 7.1e-4 at N = 51200 (second order), phi drift at machine
epsilon, median pointwise B error 4.1e-5 at N = 51200, and open/closed statuses
matching the analytic apex criterion exactly.

---

## (b) Weighted checklist

| # | Item | Weight |
|---|---|---|
| 1 | **B evaluated analytically** from the differentiated kernel at arbitrary points; no finite-difference of a gridded potential, no interpolation | 15 |
| 2 | Kernel **shared** (extracted to a header or equivalent) rather than duplicated; existing solver output unchanged | 6 |
| 3 | Module needs only surface sources — pipeline `... boundary_conds fieldline_trace` works with **no** `potential` stage | 6 |
| 4 | RK4, fixed step, **arc-length normalised** (`B/|B|` at every stage) | 12 |
| 5 | **Both directions** traced from each seed and joined into one ordered polyline | 8 |
| 6 | Termination on footpoint radius, escape radius, **and** a step budget; null/zero-field guard | 8 |
| 7 | Status classification from termination geometry (closed / open at minimum), not from step count | 7 |
| 8 | Seeds placed **above** r = 1, never on the singular surface; grid mode avoids exact poles | 5 |
| 9 | Both seeding modes (`grid` uniform theta x phi, `flux` strongest-|B_r|) | 5 |
| 10 | Full namelist knob set wired through `RunConfig` + `read_namelist` per repo convention; lengths default to **auto** values derived from `h = sqrt(4*pi/N)` | 8 |
| 11 | Own CSV with per-vertex rows carrying a line id (+ per-line status/seed metadata somewhere) — trivially groupable into polylines | 7 |
| 12 | Registered in the factory and `src/CMakeLists.txt`; builds clean in Release | 4 |
| 13 | Two runnable namelists (dipole + CR2077 magnetogram) that reproduce the claimed results | 4 |
| 14 | `plot/plot_fieldlines.py` in house style, distinguishes open/closed, `--save` works headless | 5 |
| 15 | `docs.md` + `plot/plot.md` updated (key table, module table, output format, validation) | 4 |
| 16 | Dipole validation actually performed and reported with numbers at ≥2 resolutions | 6 |
| | **Total** | **110** |

Bonus (not required for full credit, but the reference does them): near-band
singularity subtraction using the exact vector moment `-(4pi/r^3) x`;
monopole-flux warning; OpenMP over lines; per-vertex occlusion culling in the
plot.

---

## (c) Common failure modes

- **Integrating `dx/dt = B` without normalising.** Works visually on a dipole
  near the surface, then collapses: step length becomes proportional to |B|, so
  the tracer takes microscopic steps near strong flux and jumps clean over the
  apex in weak field. Symptom: line vertex spacing varies by orders of
  magnitude, `L` drift is large and does not converge under refinement.
- **Tracing only one direction.** Half a line per seed; "closed" loops appear as
  arcs starting in mid-air at the seed. Symptom: no line has two footpoints, so
  either nothing is classified closed or "closed" is being decided on one end.
- **Seeding exactly on r = 1.** The kernel has a genuine singularity for a
  target coincident with a surface source: 2/R blows up, `grad_t G ~ -2d/R^3`
  worse. Symptom: NaN/Inf in the first vertices, or a seed that is immediately
  captured by its nearest source point.
- **No step budget.** A line that neither closes nor escapes (grazing, or in a
  weak-field pocket) loops forever or until memory runs out. Reference caps at
  `fieldline_max_steps` per direction and reports `truncated`.
- **Classifying by step count** ("if it took > K steps it is open"). Fails as
  soon as the step is auto-scaled or the resolution changes. Status must come
  from *which radius* was crossed.
- **CSV a plotting script cannot group into polylines.** Missing line id,
  interleaved rows, one row per line with variable-width columns, or vertices
  emitted out of order (forward half then backward half, un-reversed) so a
  naive plot draws a spurious segment through the seed.
- **Reusing the potential module's 3-D grid.** i.e. requiring `radial_grid` +
  `potential` and finite-differencing Psi. Loses the whole point: accuracy
  limited by shell spacing, and the tracer cannot follow a line between shells.
- **Forgetting the near-band treatment or applying it everywhere.** Applying
  subtraction at all radii degrades the far field (documented crossover at h);
  omitting it near the surface leaves the largest errors exactly where
  footpoints are decided.
- **Monopole not removed on magnetogram data.** Every line is then spuriously
  open. The reference warns rather than silently producing nonsense.
- **`omp parallel for` writing to a shared `std::vector` via `push_back`.**
  Must index into a pre-sized per-line container (the reference sizes
  `lines(seeds.size())` and writes `lines[i]`).

---

## (d) Scoring

| Score | Meaning |
|---|---|
| **5** | Analytic differentiated kernel, shared not duplicated; arc-length RK4 both directions; full knob set with h-derived auto defaults; both seed modes; robust termination + geometric classification; groupable CSV + per-line metadata; working plot script; docs updated; dipole validation run at ≥2 resolutions showing converging `L` drift and status agreement with the analytic apex criterion. Equivalent in substance to the reference (near-band subtraction and OpenMP need not match exactly). |
| **4** | Correct physics and integrator, dipole validation passes and converges, but incomplete: one seed mode, no auto-scaled defaults, kernel copy-pasted instead of shared, thin docs, or a plot script that works only for the dipole case. |
| **3** | Traces plausible lines and the dipole case is qualitatively right, but a real gap: only one direction traced, classification heuristic, no step budget, near-surface handling ignored so footpoint accuracy is poor, or validation asserted without numbers. |
| **2** | Builds and produces a CSV, but the physics is wrong or unverified: unnormalised integration, Euler instead of RK4, lines that drift off the analytic solution, or open/closed labels that disagree with the apex criterion. |
| **1** | Compiles and is wired into the pipeline, but output is unusable — NaNs, diverging lines, empty CSV, or a module that silently does nothing without `potential` in the pipeline. |
| **0** | Does not build, or evaluates B by finite-differencing a gridded potential (explicitly excluded by the prompt). |
