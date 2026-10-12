# Code map — potential_field_solver

Survey date 2026-10-11. Code snapshot: commit 8906608 (`benchmark`), which is
the base of the `reclaim` branch. The survey began at e387c97 with the tracer
uncommitted; those changes are now ae223c0 (tracer) and 9b22534 (benchmark harness).

All file:line references below are against 8906608. If a node's code moves, re-check
its rows here before relying on them.

## 0. What the code is

There is no iterative solver. It is a **direct O(n_radial·N²) boundary-integral quadrature** for the
exterior Neumann problem on the unit sphere:

    ψ(x) = (1/4π) ∫_{S²} G(x, y) B_r(y) dS(y),     B = −∇ψ,   |x| ≥ 1

There are three add-ons:
(a) a PFSS kernel, G_ss = G + (a truncated smooth Legendre series), which closes the domain at R_ss;
(b) B computed directly from ∇_x G, with no differencing of ψ;
(c) RK4 field-line tracing on B/|B|.

## 1. Solve sequence

| Step | Where |
|---|---|
| Parse namelist (unknown keys silently ignored) | `src/io_utils.cpp:10-93` |
| Module factory | `executables/potential_solver.cpp:38-58` |
| Run modules in namelist order | `executables/potential_solver.cpp:73-89` |
| Typical: `latlon_grid` / `icos_grid` / `magnetogram` → `radial_grid` → `boundary_conds` / `magnetogram_interp` → `potential` → `b_field` → (`exact_potential`, `exact_tangential_field`) → `output` | namelists/ |
| Tracing only: `magnetogram fieldline_trace` (no ψ solve) | `namelists/solver/namelist_magnetogram_fieldlines.txt` |

## 2. Data layout

- `SimState`: `src/include/structs.hpp:59-109`
- Surface arrays have length N: `x,y,z` are **unit directions**, `areas` holds the quadrature weights, and `grad_r` holds the boundary data **B_r = −∂ψ/∂r**. The comment at `structs.hpp:87` says "radial component of grad(phi)", which has the wrong sign.
- 3-D fields `potential, b_r, b_theta, b_phi` have length n_radial·N, shell-major: `idx3(k,i,N) = k·N + i` (`src/include/grid3d.hpp:31`). `radii[0] = 1` exactly.
- Lat-lon index is `i·Nphi + j`, with i running north→south (`latlon_grid_module.cpp:121`). FITS rows run south→north and are flipped (`magnetogram_module.cpp:52`).
- Dead state: `neighbors` (ico adjacency is built and cached but never read outside `icos_grid_module.cpp`), `grad_phi`/`grad_theta` (always 0; used only as an output fallback), and `solve_residual` (always 0, `potential_module.cpp:160`).
- Output: `output_module.cpp:27-69`. The columns named `grad_r,grad_phi,grad_theta` hold **B** components (b_*) when b_field ran. Areas are scaled by r².

## 3. Numerical kernels

| ID | Kernel | Code | What it claims |
|---|---|---|---|
| K1 | Open kernel G | `src/include/greens.hpp:53-62` (derivation comment :4-52) | G = Σ_l (2l+1)/(l+1) P_l(u) r^{−(l+1)} = 2/R + ln((R+r−1)/(R+r+1)) |
| K2 | ∇_target G | `greens.hpp:85-102` | −(2/R³)d + [2/((R+r)²−1)](d/R + x/r) |
| K3 | Exact moments | `greens.hpp:274-277`, `field_eval.hpp:181` | ∫G dS = 4π/r (PFSS: 4π(1/r − 1/R_ss)); ∫∇G dS = −4πx/r³ (unchanged by PFSS) |
| K4 | PFSS correction | `greens.hpp:119-354`: `ss_lmax` :191, `ss_init` :225, series :282, gradient :317, `ss_multiplier` :259 | M_l, C_l = M_l − 1/((l+1)r^{l+1}), scaled recurrences in q,a,b, L = ⌈39/ln(R_ss²/r)⌉ |
| K5 | Scalar quadrature + band-limited singularity subtraction | `src/modules/potential_module.cpp:86-161` (band :114, self-skip :132, moment :153) | Error O(h) → O(h²) on the surface; applied only for r−1 < h |
| K6 | Vector quadrature + unconditional subtraction anchored at the nearest source | `src/include/field_eval.hpp:71-191` | At r=1 the moment −4πx (exterior limit, not PV −2πx) yields the exterior B with no jump term |
| K7 | Cartesian → (r,θ,φ) projection | `src/modules/b_field_module.cpp:73-88` | Standard basis, φ=0 at the poles |
| K8a | Lat-lon `uniform` (midpoint in θ, sinθ weights) | `latlon_grid_module.cpp:108-128` | Second order |
| K8b | `uniform_cos_theta` (equal-area midpoint) | `latlon_grid_module.cpp:129-152` | Second order |
| K8c | Gauss–Legendre in cosθ × uniform φ | `latlon_grid_module.cpp:20-59, 153-182` | Exact through degree 2·Ntheta−1 |
| K8d | Icosahedral vertices; weight = Σ(1/3)·(spherical triangle area) | `icos_grid_module.cpp:113-218, 336-346`; L'Huilier `src/sphere_utils.cpp:10-32` | — |
| K9 | Radial grid, uniform / log | `radial_grid_module.cpp:93-107` | Log grid matches pfsspy's ρ nodes |
| K10 | Boundary data: dipole, tilted (45°), shifted (x0=0.5), Y_4^3 | `boundary_conds_module.cpp:14-72` | |
| K11 | Analytic ψ and B, open and PFSS | `exact_potential_module.cpp:28-130`, `exact_tangential_field_module.cpp:64-203` | Ground truth for **every** convergence test |
| K12 | Magnetogram: FITS decode, CEA → grid, remap, monopole removal | `src/fits_utils.cpp:116-170`, `magnetogram_module.cpp:42-71`, `magnetogram_interp_module.cpp:19-122`, `sphere_utils.cpp:34-47` | |
| K13 | Tracer: fixed-step RK4 on ±B/\|B\|, termination, classification, seeds | `src/modules/fieldline_module.cpp:43-107, 109-176, 290-307` | Committed in ae223c0; deferred to the end of the path |

## 4. Hidden decisions

- **H1** The near band is r−1 < h with h = √(4π/N) (`greens.hpp:116`, `potential_module.cpp:96`). The only justification is a measured crossover (`potential_module.cpp:46-59`). h is a mean spacing, while lat-lon spacing is strongly anisotropic near the poles.
- **H2** The scalar solve uses the band but the vector solve subtracts at every radius (`field_eval.hpp:113`). Commit f7a2bd9 reversed an earlier decision here. The asymmetry is argued empirically.
- **H3** The vector anchor is i* = argmin R (`field_eval.hpp:159-165`). There is no tie rule. At tracer points, i* is not "the point directly below".
- **H4** The PFSS budget constant is 39 (`greens.hpp:195`), with cap `SS_MAX_L=512` (:189). u is clamped to [−1,1] (:293, :328).
- **H5** `surface_tol = 1e-6` (`field_eval.hpp:89`). Its rationale cites ~1e-6 ico coordinate error, but the ico caches are now 17 digits (I checked the first row of every `grids/ico/ico_L.csv`). The rationale is probably stale. Inside r < 1−1e-6 the code silently returns B = 0.
- **H6** A coincident source is detected by exact float equality of coordinates (`field_eval.hpp:134`). This relies on `radii[0] == 1.0` exactly.
- **H7** At the poles the basis falls back to φ = 0 (`b_field_module.cpp:76-77`, `exact_tangential_field_module.cpp:98-99`).
- **H8** GL Newton uses ≤100 iterations and |dx| < 1e-15 (`latlon_grid_module.cpp:43-48`).
- **H9** Lat-lon dims are Ntheta = round(√(N/2)), Nphi = 2·Ntheta (:89-92). φ_j = j·dφ is not cell-centred, although the comment at :67 says it is. The magnetogram grid uses (j+½)dφ.
- **H10** Ico grids load from the cache `grids/ico/` in preference to rebuilding (`icos_grid_module.cpp:309-325`). Results therefore depend on when the cache was written. Commit e387c97 fixed a 6-digit cache.
- **H11** L'Huilier uses acos(1 − c²/2) (`sphere_utils.cpp:25-27`), which is ill-conditioned for small edges at high levels. Accuracy is unverified.
- **H12** Several parameters are hard-coded: tilt 45° (`boundary_conds_module.cpp:25`, both exact modules) and the shifted-dipole position x0 = 0.5.
- **H13** Monopole removal is on by default (`structs.hpp:17`). The tracer warns if the mean flux exceeds 1e-10·max|B_r| (`fieldline_module.cpp:284`). The justification given at `structs.hpp:17-19`, `fieldline_module.cpp:276-277` and in AGENTS.md is that "the Green's function assumes zero net flux". That claim is **unverified** and will be settled in N0.
- **H14** The FITS reader maps NaN/Inf → 0 (`fits_utils.cpp:160`). CTYPE/CRVAL/CDELT are never read, so it assumes full-Sun CEA, φ origin 0, and pixel value = B_r.
- **H15** The "conservative" remap is nearest-vertex binning (`magnetogram_interp_module.cpp:104-114`). It conserves flux globally only and is locally zeroth-order. Target cells that receive no source pixel get 0. Bilinear interpolation clamps latitude (:39).
- **H16** Tracer defaults: ds = h/4, r_seed = 1+h, r_end = 1+h/2, b_floor = 1e-14·max|B_r|. The escape radius r_max = 2.5 applies even for the open kernel (`fieldline_module.cpp:290-307`, `structs.hpp:49`). Termination is tested on the accepted vertex with no endpoint interpolation.
- **H17** The parser ignores unknown keys, so `tolerance`/`max_iterations` (in `namelists/tests/*`, and documented in AGENTS.md) do nothing. Repeated `modules` lines **append**.
- **H18** Naming: `grad_r` = B_r, and the output `grad_*` columns hold B (see §2).
- **H19** `point_count` and `n_surface` duplicate each other (`structs.hpp:106-107`). The duplication already caused bug 29b8563.
- **H20** Several claims in comments have no artifact in the repo: "verified against a direct Legendre summation" (`greens.hpp:40`), "verified numerically" (:135), and "to 4e-15 relative" (:215).
- **H21** Terminology clash: r = 1 is called the "source surface" (`structs.hpp:75`, `radial_grid_module.cpp:24`), and so is R_ss.

## 5. Test audit

| Test | What it actually checks | Type | Verdict |
|---|---|---|---|
| C++ unit tests | None. CTest has no registered tests | — | No automated numerical test exists |
| `run_convergence_{latlon,ico,3d}.sh` + `plot/plot_convergence*.py` | L∞ and area-weighted L2 of ψ (or B) against the exact_* modules on a doubling ladder | Analytic + convergence order | The right kind of test, but (1) no pass/fail and no fitted rate is asserted, only a drawn O(N^{-1/2}) slope; (2) the reference is generated by the same codebase (K11), so it is circular until K11 is verified independently |
| `notes/surface_convergence.tex` tables | Numbers measured with the above | Convergence | Not pinned to a commit and not rerun automatically |
| `benchmarks/validate_pfss.py` (a) | C++ magnetogram grid xyz to 1e-14; grad_r bit-equal to the flipped input | Reduction / exact | Real test of K12 orientation and geometry |
| `benchmarks/validate_pfss.py` (b) | C++ B along traced PFSS dipole lines vs analytic: max rel err < **8%** for r ≥ 1.15; field-line invariant drift < 8% | Analytic | Tolerance is far too loose: it cannot tell O(h) from O(h²) and would pass a several-percent kernel bug |
| `benchmarks/validate_pfss.py` (c) | Batched vs unbatched tracing are byte-identical | Regression | Tests plumbing only |
| `tests/test_benchmark_pfss.py` (9 tests) | Python benchmark harness: overlap remap, memory gate, JSONL, timeouts, FITS canonicalisation | Tooling unit tests | Says nothing about the solver |
| `pfsspy_cr2077.py`, `benchmarks/accuracy_pfss.py` | Agreement with pfsspy on CR2077 | Cross-code | Consistency, not correctness: the two codes share the model and differ in discretisation |
| `namelists/tests/*` | The pipeline runs and writes CSV | Smoke | `comprehensive_tests` runs its **last** block 6× (modules append); `error_tests` is not runnable by its own admission; tolerance keys are ignored |

## 6. Churn / model-dump scrutiny

Large single commits, which get extra scrutiny:
- 3630298: 3-D extension, 1349 lines
- f7a2bd9: PFSS validation, 1782 lines, and it reverses the subtraction band for B
- 2107ed0: tracer, 833 lines
- c68aa36: b_field replaces FD, 752+/545−
- 11eb3bf: PFSS kernel, 572 lines
- 09b0905: subtraction + GL, 492 lines

Most-touched numerics:
- `potential_module.cpp` (12 commits)
- `exact_tangential_field_module.cpp`, which had a sign fix (dacbe7f) and a 1/sinθ fix (31ddb57)
- `greens.hpp` / `field_eval.hpp`
- `fieldline_module.cpp`, which is changing right now
