# Code Audit and Review

**Repository:** `potential_field_solver`  
**Original Audit Baseline:** `reclaim` (`f2fb6bb`, code pinned at `8906608`)  
**Updated On:** `main` (`0edf20f`, after branch consolidation and **H1–H6** fixes)  
**Scope:** C++17 core (`src/`, `executables/`), CMake build configuration, convergence shell scripts, and Python plotting/testing utilities.

---

## Resolution Status

All six high-severity issues (**H1–H6**) have been fixed, regression-tested (**13/13 CTest suites passing**), and committed on `main` (along with merging `add-ctest-suite`, `benchmark`, and `reclaim` into `main`):

| ID | Summary | Status | Commit |
|---|---|---|---|
| **H1** | PFSS default `fieldline_r_max` truncated escape at `2.5` when $R_{\text{ss}} > 2.5$ | **Fixed** | `d279e97` |
| **H2** | `source_surface_radius` unvalidated when `radial_grid` is omitted | **Fixed** | `4c58891` |
| **H3** | Catastrophic cancellation in `eval_B` singularity subtraction near a source | **Fixed** | `bc4d840` |
| **H4** | Zero-field `NaN` division and RK4 inner/outer boundary overshoot in `fieldline_trace` | **Fixed** | `3f66857` |
| **H5** | Precision loss and potential `NaN` in `sphere_tri_area` + zero-norm guard | **Fixed** | `c32abd7` |
| **H6** | Non-consistent, single-threaded brute-force `interp_conservative` remap | **Fixed** | `0edf20f` |
| **M1–M2, M4–M6** | Medium-severity safety, I/O, and edge-case issues | Open | — |
| **M3** | 64-bit `std::size_t` 3-D indexing (`idx3` and target loops) | **Fixed** | `3bff37d` |
| **P1** | Hoist target radius `rt` and `r_hat` out of inner $O(N)$ kernel loops | **Fixed** | `91abd9c` |
| **P2** | OpenMP `schedule(guided)` for balanced 3-D PFSS shells | **Fixed** | `6b31ef8` |
| **P3** | Reuse accepted vertex `B` as next RK4 `k1` (4 instead of 5 evals/step) | **Fixed** | `116d685` |
| **P4** | Per-triangle heap allocations in icosahedral construction | Open | — |
| **B3 + 3-Way Bench** | Benchmark harness fixes + `cpp_volume` (`fieldline_eval_mode interp`) | **Fixed** | `5e1131a`, `eecb686` |
| **Build / Tests** | C++ CTest unit-test suite merged (`cb5eba2`); compiler warnings & cleanup remain open | Partial | `cb5eba2` |

---

## Executive Summary

The core mathematical kernels—the rationalized exterior Neumann Green's function, its target gradient, the overflow-safe PFSS correction recurrence, and the four analytic reference fields—are algebraically sound, cleanly structured, and well positioned for a future Kokkos port.

The audit identified:
- **6 high-severity correctness and numerical bugs** (silent PFSS escape-radius truncation for $R_{\text{ss}} > 2.5$, missing $R_{\text{ss}}$ validation outside `radial_grid`, catastrophic cancellation in `eval_B` singularity subtraction near sources, zero-field `NaN` & RK4 boundary overshoot in `fieldline_trace`, precision loss and potential `NaN` in `sphere_tri_area`, and a non-consistent brute-force `interp_conservative` remap).
- **6 medium-severity safety, I/O, and edge-case issues** (FITS parser non-null-terminated reads and missing `BLANK`/WCS handling, silent namelist parser footguns, 32-bit `int` overflow risks, icosahedral cache fragility, precondition/consistency gaps, and hardcoded uniform radii in `run_convergence_3d.sh`).
- **4 straightforward performance hotspots** (redundant `sqrt` evaluations inside $O(N)$ inner loops, OpenMP load imbalance on PFSS 3-D shells, 5-vs-4 `eval_B` calls per RK4 step, and per-triangle heap allocations in icosahedral construction).
- **Build and testing gaps** (no compiler warnings enabled, no C++ unit-test target, non-portable `M_PI`, and dead state fields).

---

## 1. High-Severity Correctness & Numerical Bugs

### H1. PFSS escape radius silently truncated at `2.5` when $R_{\text{ss}} > 2.5$
- **Location:** `src/include/structs.hpp:49`, `src/modules/fieldline_module.cpp:305-307`
- **Details:** `RunConfig::fieldline_r_max` defaults to `2.5` instead of `0.0` (unset/auto). In `FieldlineModule::execute`:
  ```cpp
  double r_escape = cfg.fieldline_r_max;
  if (rss > 0.0)
    r_escape = (r_escape > 0.0 && r_escape < rss) ? r_escape : rss;
  ```
  Because the code cannot distinguish the default `2.5` from an explicit user setting, any PFSS run with `source_surface_radius` $> 2.5$ (e.g., `3.0` or `3.5`) silently truncates and classifies field lines as `open` at $r = 2.5$ instead of $R_{\text{ss}}$. This contradicts `docs.md` ("With a source surface the escape radius defaults to $R_{\text{ss}}$ rather than `fieldline_r_max`").
- **Recommendation:** Default `fieldline_r_max` to `0.0` (auto: use `rss` when `rss > 0`, otherwise `2.5`), or track explicit presence via `std::optional<double>` / a boolean flag.

### H2. `source_surface_radius` is unvalidated whenever `radial_grid` is not in the pipeline
- **Location:** `src/modules/radial_grid_module.cpp:61-79` vs. `src/modules/potential_module.cpp:87,119`, `src/modules/b_field_module.cpp:37`, `src/modules/fieldline_module.cpp:298`, `src/modules/exact_potential_module.cpp:140`, `src/modules/exact_tangential_field_module.cpp:220`
- **Details:** Checks enforcing `rss > 1.0`, `r_max <= rss`, and `ss_lmax(rss, rss) < SS_MAX_L` exist only inside `RadialGridModule`. Surface-only pipelines (`n_radial = 1`, no `radial_grid`) and direct tracing pipelines (`magnetogram fieldline_trace`) bypass all validation:
  - `0 < rss <= 1.0` causes `inv_rss2 >= 1` in `ss_init` (`src/include/greens.hpp:236-246`), producing exponential overflow and `NaN`.
  - `1.0 < rss < ~1.08` hits the `SS_MAX_L = 512` clamp in `ss_lmax`, silently truncating the PFSS correction series before double precision is reached.
- **Recommendation:** Extract a shared `validate_source_surface(double rss, double r_max)` helper in `greens.hpp` (or a small validation utility) and call it at entry in every module that consumes `source_surface_radius`.

### H3. Catastrophic cancellation in `eval_B` singularity subtraction near a source
- **Location:** `src/include/field_eval.hpp:134-178`
- **Details:** `eval_B` locates the nearest source `istar` in the same loop that accumulates `sx, sy, sz` and `kx, ky, kz`, adding `istar`'s contribution during the loop and subtracting it back out afterward (`lines 173-178`). When a target sits very close to a surface source ($r - 1 \ll h$, or within floating-point roundoff of a surface vertex so the exact equality `state.x[j] == xt && ...` at line 134 misses), $|\nabla_t G_{i^*}| \sim 2/(r-1)^2$ can be orders of magnitude larger than the final sum. Adding and subsequently subtracting it destroys precision through catastrophic cancellation.
- **Recommendation:** Hold back the current nearest-source candidate (`istar`, `ax_star`, `ay_star`, `az_star`) during the loop and accumulate the *previous* best candidate into `sx/kx` only when a closer source is found. The final `istar` term is then never added to the sums—eliminating cancellation with zero extra passes.

### H4. Zero-field `NaN` division and RK4 boundary overshoot in `fieldline_trace`
- **Location:** `src/modules/fieldline_module.cpp:52-84, 284-296`, `src/include/field_eval.hpp:89-93`
- **Details:**
  1. If `grad_r` is identically zero (`bmax == 0`), `b_floor = 1e-14 * bmax = 0.0`. Inside `trace_direction`, `if (bm < b_floor)` evaluates `0.0 < 0.0` (false), causing `bx / bm` to evaluate `0.0 / 0.0 = NaN` for all `max_steps` iterations. Line 284 (`flux / btot`) also lacks a `btot > 0` guard.
  2. During RK4 intermediate stages (`k2, k3, k4`), a trial point can step below $r = 1 - 10^{-6}$, where `eval_B` returns `(0, 0, 0)` and `trace_direction` misclassifies a footpoint termination as `Stop::null_point` (`"null"`). Likewise, a trial stage can step above $R_{\text{ss}}$, evaluating the PFSS kernel outside its domain of validity.
- **Recommendation:** Guard `bmax == 0` / use `bm <= b_floor` (with a tiny positive floor), guard `btot > 0`, and check trial stage radii against `[1.0, r_escape]` so sub-surface overshoots classify as `footpoint` (or shrink the final step to hit the boundary cleanly).

### H5. Loss of precision and potential `NaN` in `sphere_tri_area`
- **Location:** `src/sphere_utils.cpp:10-32`
- **Details:**
  - Arc lengths are computed as `std::acos(1.0 - 0.5 * sq(d))`. For small triangles at high icosahedral refinement (`icos_levels = 10`, $d \approx 3 \times 10^{-3}$), $1 - \frac{1}{2}d^2$ suffers catastrophic cancellation, losing ~5 digits of accuracy; the argument is also unclamped to `[-1, 1]`.
  - L'Huilier's formula computes `std::sqrt(z)` without clamping `z >= 0.0`; minor negative roundoff on nearly degenerate triangles yields `NaN`.
  - `project_to_sphere` (`src/sphere_utils.cpp:4-8`) has no guard against `norm == 0`.
- **Recommendation:** Compute edge arc lengths with the chord half-angle identity `2.0 * std::asin(std::min(1.0, 0.5 * std::sqrt(sq(d))))` and clamp `std::sqrt(std::max(0.0, z))`.

### H6. `interp_conservative` is non-consistent and $O(N_{\text{src}} N_{\text{tgt}})$ single-threaded
- **Location:** `src/modules/magnetogram_interp_module.cpp:78-122`
- **Details:** Every source pixel deposits 100% of its flux into the single nearest target vertex, after which `grad_r[k] = flux[k] / state.areas[k]`.
  - If the target grid is finer than the source magnetogram, target vertices that capture no source pixel centers receive `0.0` (creating holes).
  - Even when coarsening, whenever the sum of captured source pixel areas $\sum A_{\text{src}}$ does not equal `state.areas[k]` (common on non-equal-area or misaligned grids), a constant field $B_r = 1$ is **not preserved**.
  - The brute-force double loop is unparallelized ($O(N_{\text{src}} N_{\text{tgt}})$), which is prohibitively slow for full-resolution HMI maps ($3600 \times 1440$).
- **Recommendation:** Implement true cell-overlap area-weighted conservative remapping (or spatial indexing + cell overlap), and parallelize with OpenMP.

---

## 2. Medium-Severity Safety, I/O & Edge-Case Issues

### M1. FITS parser memory safety, missing `BLANK`, and unchecked WCS assumptions
- **Location:** `src/fits_utils.cpp:34-165`, `src/modules/magnetogram_module.cpp`, `src/modules/magnetogram_interp_module.cpp`
- **Details:**
  - `header_value()` returns a raw pointer into the non-null-terminated `std::vector<char> data`. Passing it to `std::atoi` / `std::atof` (`lines 53, 59`) can scan across 80-byte FITS card boundaries or past the end of `data` on malformed headers.
  - Integer FITS images (`BITPIX = 16, 32`) represent missing pixels via the `BLANK` header keyword rather than IEEE `NaN`; `read_fits_gz` ignores `BLANK`, converting missing pixels into spurious physical field values via `bzero + bscale * raw`.
  - `MagnetogramModule` and `MagnetogramInterpModule` hardcode full-sphere, south-to-north CEA geometry without verifying `NAXIS == 2`, `CTYPE1/2`, `CRPIX*`, `CRVAL*`, or `CDELT*`.
  - `#if __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__` (`lines 75, 86`) is compiler-specific (GCC/Clang). On a compiler where neither macro is defined, `#if 0 == 0` evaluates true silently, which would corrupt bytes on a big-endian target.
- **Recommendation:** Copy each matched 80-byte card slice into a null-terminated `std::string` and parse with `std::strtol`/`std::strtod`; handle `BLANK` for integer `BITPIX`; validate essential FITS/CEA header cards; use explicit portable byte-unpacking (like `decode_int32_be` already does) or C++20 `std::endian`.

### M2. Namelist parser silently drops unknown keys and mishandles inline comments
- **Location:** `src/io_utils.cpp:6-93`
- **Details:**
  - Unrecognized keys (e.g., typos such as `source_suface_radius`, or documented-but-unparsed keys `tolerance` and `max_iterations` — see `issues.tex` I3) are silently ignored.
  - Only lines with `line[0] == '#'` are skipped. Inline comments break `modules ...` (appending `#` and comment tokens as module names) and `getline`-parsed paths (`magnetogram_file`, `fieldline_*_file`).
  - Stream extractions (`ss >> cfg.point_count`, etc.) do not check for parse errors.
  - `parse_bool` only recognizes `"true"`, `"True"`, `"1"`, silently treating `"TRUE"` or `"yes"` as `false`.
- **Recommendation:** Strip `#` comments before tokenization, reject unknown keys (or explicitly warn), validate numeric/boolean tokens, and trim trailing whitespace on path values.

### M3. 32-bit signed `int` overflow risks
- **Location:** `src/include/grid3d.hpp:31`, `src/modules/potential_module.cpp:91`, `src/modules/b_field_module.cpp:51`, `src/modules/icos_grid_module.cpp:49,306`
- **Details:**
  - `idx3(int k, int i, int n_surface)` returns `int`, and `n_targets = n_radial * N` is stored as `int` even when passed to `std::size_t` allocations. High-resolution 3-D runs where `n_radial * n_surface > 2^31 - 1` invoke signed integer overflow (UB).
  - `10 * static_cast<int>(std::pow(4, levels - 1)) + 2` uses floating-point `std::pow` and overflows `int` for `levels >= 15` (`tri_count` overflows at `levels >= 14`), with no upper-bound check on `icos_levels`.
- **Recommendation:** Use `std::size_t` (or `std::int64_t`) for `idx3` and target counts, and use integer bit-shifts with an explicit upper bound on `icos_levels`.

### M4. Icosahedral grid cache fragility
- **Location:** `src/modules/icos_grid_module.cpp:25-108, 309-359`
- **Details:**
  - `load_precomputed_grid` does not verify that `i == point_count` after reading the CSV (a truncated file silently leaves trailing zeros) and does not check `pos1/pos2/pos3 != std::string::npos` before calling `substr`.
  - Cache paths are relative to the working directory (`grids/ico/ico_<levels>.csv`).
  - Cache files are written directly rather than via temp-file + atomic rename, so concurrent runs on an uncached level can corrupt the shared CSV.
- **Recommendation:** Validate row counts and delimiters on load, and write caches via a unique temp file + `std::filesystem::rename`.

### M5. Precondition, state-consistency, and convention gaps
- **Location:** `src/modules/potential_module.cpp`, `src/modules/output_module.cpp:46,54`, `src/modules/latlon_grid_module.cpp:67,120,144,174`, `src/modules/boundary_conds_module.cpp:78`, `executables/potential_solver.cpp:60-95`
- **Details:**
  - `PotentialModule::execute` lacks the `N > 0` / array-size preconditions enforced in `BFieldModule` and `FieldlineModule`.
  - `OutputModule::write_shell` checks `!state.potential.empty()` instead of `state.potential.size() >= static_cast<std::size_t>(state.n_radial) * N`, risking out-of-bounds access if `n_radial > 1` with a surface-sized `potential` vector (e.g., if a surface grid module runs after `radial_grid`).
  - `LatLonGridModule` comments state *"Points are cell-centred in each direction"*, but the implementation sets `phi = j * dphi` (node-centred in $\phi$), offset by $\frac{1}{2}\Delta\phi$ relative to `MagnetogramModule` (`phi = (j + 0.5) * dphi`).
  - `BoundaryCondsModule::execute` silently returns when `point_count == 0` instead of throwing.
  - `main()` in `potential_solver.cpp` has no top-level `try/catch` (uncaught exceptions call `std::terminate`) and opens `cfg.fieldline_metrics_file` without creating missing parent directories.

### M6. `run_convergence_3d.sh` hardcodes uniform radii
- **Location:** `run_convergence_3d.sh:114-116`
- **Details:** When generating `radii.txt` and `shell_*/run_info.txt`, the script computes `1.0 + k * (rmax - 1.0) / (n - 1)` in Python, ignoring `radial_grid_type log` if configured in the base namelists, even though `OutputModule` already writes the authoritative radii to `<stem>_shells.txt`.
- **Recommendation:** Read shell radii directly from the solver's generated `_shells.txt` manifest (or branch on `radial_grid_type`).

---

## 3. Performance Hotspots

| Area | Location | Issue | Suggested Improvement |
|---|---|---|---|
| **Redundant `sqrt` in inner $O(N)$ loops** | `src/include/greens.hpp:59,92,288,325` | `rt = std::sqrt(xt*xt + yt*yt + zt*zt)` is recomputed for every source `j`, and **twice per source** when PFSS is active (once in the open kernel, once in the PFSS overload), despite being invariant across the entire source loop. | Pass precomputed `rt` (and `rhx, rhy, rhz` for PFSS) into internal kernel overloads. |
| **OpenMP load imbalance on PFSS 3-D grids** | `src/modules/potential_module.cpp:107`, `src/modules/b_field_module.cpp:57` | `schedule(static)` over shell-major `t` assigns outer shells—where PFSS `lmax` is ~2× larger (`L = 43` at $r = 2.5$ vs. `L = 22` at $r = 1$)—exclusively to the last threads. | Use `schedule(guided)` or `schedule(dynamic, chunk)`. |
| **5 vs. 4 `eval_B` calls per RK4 step** | `src/modules/fieldline_module.cpp:87` | Each RK4 step calls `eval_B` a 5th time to store `B` at the accepted vertex instead of reusing it as `k1` of the next step. | Carry `(bx, by, bz)` from step $n$ into `k1` of step $n+1$ for an immediate ~20% tracer speedup with identical arithmetic. |
| **Per-triangle heap allocations** | `src/modules/icos_grid_module.cpp:339-342`, `src/sphere_utils.cpp:14-23` | `sphere_tri_area` accepts `std::vector<double>` and allocates 3 temporary `std::vector`s internally—6 heap allocations per triangle (~30M allocations at level 10). | Replace `std::vector<double>` 3-vectors with `std::array<double, 3>` (or `double[3]`). |

---

## 4. Build, Architecture & Testing Gaps

1. **No compiler warnings enabled in CMake:** `CMakeLists.txt` and `src/CMakeLists.txt` do not enable `-Wall -Wextra` (or `-Wpedantic`).
2. **C++ unit test suite (`CTest`) — *Resolved in `cb5eba2`*:** The dependency-free 13-suite CTest harness from `add-ctest-suite` is now merged into `main` and expanded with regression tests for **H1–H6**.
3. **Portability of `M_PI`:** Used across multiple `.cpp`/`.hpp` files without a portable `constexpr double` fallback (`M_PI` is a POSIX extension, not guaranteed by standard C++17 `<cmath>`).
4. **macOS OpenMP CMake shim:** `src/CMakeLists.txt:30-38` runs `brew --prefix libomp` without checking the exit status, producing an obscure failure if Homebrew or `libomp` is absent.
5. **Already-tracked items in `docs/reclaim/notes/reclaim/issues.tex`:**
   - **I1:** Unscripted verification claims in comments (Legendre sum, PFSS recurrence accuracy, moments).
   - **I2:** Potentially stale `surface_tol = 1e-6` rationale in `field_eval.hpp:89` (citing the old 6-digit icosahedral cache, now 17-digit `max_digits10`).
   - **I3:** `namelists/tests/namelist_comprehensive_tests.txt` runs its last configuration six times because `read_namelist` appends `modules` while overwriting scalar keys; `tolerance` and `max_iterations` are documented but ignored.
   - **I4:** Loose analytic tolerances (`3%`, `8%`) in `benchmarks/validate_pfss.py`.
   - **I5:** Dead state fields (`state.neighbors` plus sidecar `_neighbors.csv` generation/loading in `icos_grid_module.cpp`, `state.grad_phi`, `state.grad_theta`, `state.solve_residual`).
   - **I6:** Theoretical justification of monopole removal (`N0` in `docs/reclaim/PLAN.md`).

---

## 5. Strengths

- **Verified core mathematics:** The rationalized open kernel $G = 2/R + \ln((R+r_t-1)/(R+r_t+1))$, its target gradient, the overflow-safe PFSS multiplicative recurrence (`q, a, b`) in `ss_init`, the Legendre derivative recurrence, and all four analytic reference fields (`dipole`, `tilted_dipole`, `shifted_dipole`, `y43`) are algebraically consistent and cleanly derived.
- **Clean architecture & Kokkos readiness:** Header-only, pure-arithmetic kernels (`greens.hpp`, `field_eval.hpp`), flat shell-major indexing through a single seam (`grid3d.hpp`), full `max_digits10` CSV precision, and clear engineering documentation make the codebase straightforward to maintain and port.
