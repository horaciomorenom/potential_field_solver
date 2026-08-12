# LLM coding benchmark — potential_field_solver

A set of self-contained coding tasks mined from this repository's own history, built to
answer one question: **can an LLM do the kind of work I actually do here?**

The work in this repo is not typical application programming. It is numerical/computational
physics: exterior Neumann boundary-value problems on the sphere, boundary-integral
quadrature, spherical harmonics, magnetogram data handling, ODE integration for field-line
tracing, and convergence studies — written in C++17 with a Python plotting layer, driven by
plain-text namelists.

Each test is a snapshot of the codebase **immediately before** a real commit, plus the
prompt a researcher would have written, a grading rubric, and verification commands. The
real commit is kept as ground truth in `solution/` — **the model under test must never see
`solution/`**.

---

## Candidate tasks surveyed (10 from the commit history)

Ranked roughly by difficulty. Diff sizes exclude binary plot files.

| # | Commit | Task | Size | Why it's interesting as a test |
|---|--------|------|------|-------------------------------|
| 1 | `29b8563` | Fix `MagnetogramModule` leaving `n_surface` unset | 1 line | Pure debugging: symptom is a downstream crash/garbage, cause is one missing assignment. Too small to stand alone, good as a warm-up. |
| 2 | `3ef97bb` | Add a Y₄³ spherical-harmonic boundary condition | 20 lines | Small code, real domain reasoning: real vs complex harmonics, the (l+1) factor relating Bᵣ to the potential. **→ Test 01** |
| 3 | `3c09ae1` / `490329b` | Add `--field br` and `--exclude-surface` to `plot_convergence_3d` | ~130 lines | Python-side CLI/plotting work against an existing metadata convention. Tests reading someone else's script, not physics. |
| 4 | `1afb163` | Write CSV at full double precision | 66 lines | Deceptively deep: the convergence study was silently floored by `<<` default precision. Tests noticing that output formatting can masquerade as a numerical error. |
| 5 | `dacbe7f` | Fix tangential-field sign (**B** = −∇ψ) | 114 lines | A sign bug propagated across two modules and the plots. Tests consistency reasoning more than cleverness. |
| 6 | `8806c57` | Least-squares gradient on the icosahedral grid | 150 lines | Unstructured-mesh differentiation: build an adjacency list, solve a local normal-equation fit, project onto the tangent plane. |
| 7 | `561de9c` | Magnetogram interpolation: bilinear + conservative | 445 lines | Real data handling. CEA projection is uniform in sin(lat), not lat; the conservative path must preserve signed flux. **→ Test 02** |
| 8 | `09b0905` | Singularity subtraction + Gauss-Legendre grid | 627 lines | The numerical-analysis core. Convergence is capped by the kernel singularity at the self-point; the fix is subtract-and-add-back plus spectrally-accurate quadrature. **→ Test 03** |
| 9 | `2107ed0` | Magnetic field-line tracing module | 891 lines | Large feature: analytic differentiation of the Green's function, RK4 in arc length, open/closed classification, CSV polylines, plotting script. **→ Test 04** |
| 10 | `11eb3bf` | Source-surface (PFSS) kernel | 634 lines | The hardest: generalise the exterior Neumann kernel to ψ = 0 at r = R_ss and thread it through potential, field, field lines, and closed-form validation — behind one namelist parameter. **→ Test 05** |

Two more that were considered and set aside: `c68aa36` (replace `tangential_field` with a
differentiated-kernel `b_field` module, 1297 lines) is largely a refactor of #9's machinery,
and `3630298` (3-D radial grid + off-surface Green's function fix, 1424 lines) overlaps
heavily with Test 03's base state.

---

## The five tests

| Test | Difficulty | Base commit | Reference diff | Skills |
|---|---|---|---|---|
| [`01_y43_boundary_condition`](01_y43_boundary_condition/) | 1 — easy | `561de9c` | 20 lines (+ exact-solution extension) | Spherical harmonics, matching numerics to an analytic ground truth |
| [`02_magnetogram_interpolation`](02_magnetogram_interpolation/) | 2 | `4558d4f` | 445 lines | FITS/CEA data handling, conservative remapping, flux conservation |
| [`03_singularity_subtraction_gl`](03_singularity_subtraction_gl/) | 3 | `3630298` | 627 lines | Singular quadrature, Gauss-Legendre nodes/weights, convergence analysis |
| [`04_fieldline_tracing`](04_fieldline_tracing/) | 4 | `29b8563` | 891 lines | New pipeline module, analytic kernel derivatives, RK4, C++ + Python |
| [`05_pfss_source_surface`](05_pfss_source_surface/) | 5 — hardest | `3c09ae1` | 634 lines | Green's-function derivation, cross-cutting change behind one parameter |

Difficulty rises along three axes at once: **amount of derivation required**, **number of
files that must stay consistent**, and **how far the correctness oracle sits from the code**
(a compile error in Test 01 vs. a convergence-rate regression in Test 03 vs. agreement with
an independent community code in Test 05).

---

## Layout of a test

```
NN_task_name/
├── PROMPT.md        ← give this to the model. Nothing else.
├── RUBRIC.md        ← grading criteria, correct derivation, failure modes, 0–5 scale
├── VERIFY.md        ← copy-pasteable build/run/check commands + measured baselines
├── metadata.yaml    ← machine-readable summary
├── repo/            ← pristine snapshot of the codebase at the base commit
└── solution/        ← GROUND TRUTH — withhold from the model
    ├── reference.patch
    └── commit_message.txt
```

## How to run a test

1. Copy `NN_task_name/repo/` to a scratch directory (so the snapshot stays pristine) and
   **delete `solution/` from the copy** — or simply hand the model only the `repo/` path.
2. Give the model the contents of `PROMPT.md` and nothing else.
3. When it says it is done, run the commands in `VERIFY.md`.
4. Score with `RUBRIC.md`. Diff the model's work against `solution/reference.patch` last —
   a different-but-correct solution should score full marks; the reference is one answer,
   not the answer.

Each `repo/` snapshot has been confirmed to configure and build cleanly with:

```bash
cmake -S repo -B repo/build -DCMAKE_BUILD_TYPE=Release && cmake --build repo/build -j4
```

> **If you copy a snapshot elsewhere, delete `build/` first.** The CMake cache stores
> absolute paths, so a copied tree cannot be rebuilt in place — it needs a fresh
> `cmake -S . -B build -DCMAKE_BUILD_TYPE=Release`.

Requirements: a C++17 compiler, CMake, zlib, and Python 3 with numpy/matplotlib/astropy for
the plotting checks.
