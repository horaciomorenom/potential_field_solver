# Reclaim plan — potential_field_solver

**Where things live**
- The reclaim document is your own notes, mounted as a submodule at `docs/reclaim/notes`
  (origin: the Dropbox repo `#magnetogram/#notes`, which also has an `overleaf` remote).
  The rest of the repo (`notes/*.md`, `notes/surface_convergence.tex`, the derivations in
  code comments, `docs.md`) is model-written. Treat it as transcription-grade, not as your derivations.
- `docs/reclaim/codemap.md` is the survey: kernels K1–K13, hidden decisions H1–H21,
  and the test audit, all with file:line. It is the appendix-to-be.
- The code is pinned at 8906608, the base of branch `reclaim`. Numerical code is not edited
  while reclaiming. Suspected bugs go to *Open issues* below and get fixed later, under the centaur gate.
- The vibe-coded benchmark (`benchmark_pfss.py`, `benchmarks/`, `tests/`) is kept for
  reference only. Your own benchmark is N12.

**Per-node loop:** Predict → Transcribe → Derive → Check → Reconcile → Hand check →
Evidence → Explain back → Close (`EQ:` tags in code, tick here).

## Status

- **Current node:** N0 (not started)
- **Done:** —

## Nodes

Size is in sittings. "Notes" means what `notes/main.tex` (at b0202a1) already has for that node.

### N0 — Problem, assumptions, units  *(1)*
- **Code:** `structs.hpp:17-31` (monopole, R_ss), `boundary_conds_module.cpp` header comments, `greens.hpp:119-131`
- **Derive:**
  - the BVP for the open case (decay at ∞) and the PFSS case (ψ(R_ss)=0);
  - the sign convention linking ∂ψ/∂n, ∂ψ/∂r and B_r;
  - whether either problem needs a condition on the net flux ∮B_r dS, and so whether monopole removal is a mathematical requirement or a physical choice;
  - units and scalings (r in R_sun; B in map units; ψ in?).
- **Notes:** §Solar Magnetic Fields (eq:force-free → eq:bc_outer) and §Integral Equation Formulation state the PFSS BVP. The open problem is not stated, and neither are flux or units.
- **Prereqs:** none
- [ ] Predict [ ] Transcribe [ ] Derive [ ] Check [ ] Reconcile [ ] Hand check [ ] Evidence [ ] Explain back [ ] Close

### N1 — Open kernel G  *(1–2)*
- **Code:** `greens.hpp:53-62`
- **Derive:**
  - the series G = Σ(2l+1)/(l+1) P_l(u) r^{-(l+1)} from the BVP;
  - the closed form 2/R + ln((R+r−1)/(R+r+1)) and its equivalence to Bjerknes;
  - the singular behaviour as R → 0.
- **Notes:** eq:bjerknes is cited (Koshlyakov–Smirnov–Gliner p. 351), not derived. eq:greens_stable and eq:bjerknes_simple are stated.
- **Prereqs:** N0
- [ ] Predict [ ] Transcribe [ ] Derive [ ] Check [ ] Reconcile [ ] Hand check [ ] Evidence [ ] Explain back [ ] Close

### N2 — Kernel gradient and exact moments  *(1)*
- **Code:** `greens.hpp:85-102, 274-277`; `field_eval.hpp:39-44, 181`
- **Derive:**
  - ∇ₓG;
  - ∮G dS = 4π/r;
  - ∮∇ₓG dS = −4πx/r³;
  - the exterior limit vs the principal value at r = 1.
- **Notes:** none.
- **Prereqs:** N1
- [ ] Predict [ ] Transcribe [ ] Derive [ ] Check [ ] Reconcile [ ] Hand check [ ] Evidence [ ] Explain back [ ] Close

### N3 — Open analytic references  *(1)*
- **Code:** `boundary_conds_module.cpp:14-72`; open branches of `exact_potential_module.cpp:28-130` and `exact_tangential_field_module.cpp:64-203`
- **Derive:** ψ, B_r, B_θ, B_φ for the dipole, tilted dipole, shifted dipole and Y₄³, at every r ≥ 1.
- **Notes:** §Boundary Conditions derives the dipole ψ and B_r at r=1. Tilted, shifted and Y₄³ are stated at r=1. B_θ, B_φ and the r-dependence are missing.
- **Prereqs:** N0. Why early: every later convergence test uses these as ground truth.
- [ ] Predict [ ] Transcribe [ ] Derive [ ] Check [ ] Reconcile [ ] Hand check [ ] Evidence [ ] Explain back [ ] Close

### N4a — Layout, lat-lon and Gauss–Legendre quadrature, radial grid, output  *(1)*
- **Code:** `grid3d.hpp:31`; `latlon_grid_module.cpp`; `radial_grid_module.cpp:93-107`; `output_module.cpp:27-69`
- **Derive:**
  - the midpoint rules and the expected order of each;
  - Gauss–Legendre nodes, weights and exactness 2n−1;
  - what each rule does on the smooth part vs the singular part of G.
- **Notes:** §Equal Area and §Equi-angular grids, with weights. Gauss–Legendre and the radial grid are missing.
- **Prereqs:** N0
- [ ] Predict [ ] Transcribe [ ] Derive [ ] Check [ ] Reconcile [ ] Hand check [ ] Evidence [ ] Explain back [ ] Close

### N4b — Icosahedral quadrature  *(1)*
- **Code:** `icos_grid_module.cpp:113-218, 336-346`; `sphere_utils.cpp:10-32`
- **Derive:** the vertex rule with ⅓-triangle weights and its order; L'Huilier; the cache behaviour (H10).
- **Notes:** §Icosahedral Grid covers construction and N(n).
- **Prereqs:** N4a
- [ ] Predict [ ] Transcribe [ ] Derive [ ] Check [ ] Reconcile [ ] Hand check [ ] Evidence [ ] Explain back [ ] Close

### N5 — Scalar quadrature and singularity subtraction (surface)  *(1–2)*
- **Code:** `potential_module.cpp:86-161`
- **Derive:**
  - why punctured quadrature of the 1/R kernel is O(h);
  - the subtracted form;
  - why it gives O(h²);
  - why the j=i term vanishes.
- **Notes:** §Self-term derives the **superseded** spherical-cap self-term. The code replaced it with subtraction in 09b0905.
- **Prereqs:** N1, N2, N4a
- [ ] Predict [ ] Transcribe [ ] Derive [ ] Check [ ] Reconcile [ ] Hand check [ ] Evidence [ ] Explain back [ ] Close

### N6 — Near-band criterion (decision node)  *(1)*
- **Code:** `greens.hpp:116`; `potential_module.cpp:46-59, 96, 114`
- **Derive:** the off-surface near-singular quadrature error. Then justify, replace or remove r − 1 < h (H1).
- **Notes:** none.
- **Prereqs:** N5
- [ ] Predict [ ] Transcribe [ ] Derive [ ] Check [ ] Reconcile [ ] Hand check [ ] Evidence [ ] Explain back [ ] Close

### N7 — Vector field `eval_B`  *(2)*
- **Code:** `field_eval.hpp:71-191`; `b_field_module.cpp:59-89`
- **Derive:**
  - the subtraction anchored at the nearest source;
  - the Cauchy-kernel argument at r=1;
  - the claimed O(h) surface tangential error;
  - why the subtraction is unconditional (H2).
- **Notes:** §Tangential Field Reconstruction derives the **superseded** FD and least-squares schemes. Replaced in c68aa36.
- **Prereqs:** N2, N5
- [ ] Predict [ ] Transcribe [ ] Derive [ ] Check [ ] Reconcile [ ] Hand check [ ] Evidence [ ] Explain back [ ] Close

### N8 — PFSS kernel and PFSS references  *(2)*
- **Code:** `greens.hpp:119-354`; PFSS branches of both `exact_*` modules
- **Derive:**
  - M_l and C_l;
  - the q, a, b scaled recurrences;
  - the P_l′ recurrence;
  - the truncation constant 39 (H4);
  - the moments under PFSS;
  - the PFSS dipole and Y₄³ references.
- **Notes:** none, apart from the PFSS BVP in N0.
- **Prereqs:** N1, N2, N3
- [ ] Predict [ ] Transcribe [ ] Derive [ ] Check [ ] Reconcile [ ] Hand check [ ] Evidence [ ] Explain back [ ] Close

### N9 — Magnetogram ingestion  *(1)*
- **Code:** `fits_utils.cpp:116-170`; `magnetogram_module.cpp:42-71`; `magnetogram_interp_module.cpp:19-122`; `sphere_utils.cpp:34-47`
- **Derive:** CEA geometry and orientation; what each remap conserves (H15); monopole removal (H13, after N0); FITS assumptions (H14).
- **Notes:** figure only.
- **Prereqs:** N0, N4a
- [ ] Predict [ ] Transcribe [ ] Derive [ ] Check [ ] Reconcile [ ] Hand check [ ] Evidence [ ] Explain back [ ] Close

### N11 — Verification closeout  *(1–2)*
- **Derive:** a test matrix with asserted rates; G against a direct Legendre sum; ψ(R_ss) = 0; independent checks of N3 and N8.
- **Notes:** §Convergence and Error Analysis has figures from the pre-subtraction code. They are useful as a historical baseline, since they show O(N^{-1/2}).
- **Prereqs:** all of the above
- [ ] Predict [ ] Transcribe [ ] Derive [ ] Check [ ] Reconcile [ ] Hand check [ ] Evidence [ ] Explain back [ ] Close

### Deferred
- **N10 — Field-line tracer** (`fieldline_module.cpp`). Your lowest priority; do it after N11. Prereqs: N7, N8.
- **N12 — Your own benchmark.** Designed by you. The vibe-coded harness and `validate_pfss.py` are reference only.

## Open mismatches

Format: node · type (code bug / derivation error / convention / undecided) · description · status.

*(none yet)*

## Decisions log

- **D1 (open).** Should the superseded sections of `notes/main.tex` (self-term, FD/LSQ tangential field, old convergence figures) stay as history or be replaced?
- **D2 (open).** Where should reclaim content go inside the notes repo: new sections in `main.tex`, or a separate `reclaim.tex` with `\input` files that shares the preamble?

## Open issues (suspected bugs, unverified pieces)

- **I1.** The comments claim a Legendre-sum check of G, `ss_init` accuracy to 4e-15, and moment checks (H20). No script for any of these exists.
- **I2.** The rationale for `surface_tol = 1e-6` cites the old 6-digit ico cache. It is probably stale (H5).
- **I3.** `namelist_comprehensive_tests.txt` runs its last block 6×. `tolerance`/`max_iterations` are ignored and documented in AGENTS.md (H17).
- **I4.** `validate_pfss.py` analytic tolerances (3%, 8%) are too loose to discriminate convergence orders.
- **I5.** Dead state: `neighbors`, `grad_phi`/`grad_theta`, `solve_residual`.
- **I6.** The justification "the Green's function assumes zero net flux" (H13) is unverified. It belongs to N0.

## Queued checks on your notes

<details>
<summary>Spoilers: read only after you've done Predict and Derive for the node.</summary>

Line numbers refer to `docs/reclaim/notes/main.tex` at b0202a1.

- **N0:** L137 (eq:bc_inner) and L323 use different sign conventions for ∂ψ/∂r vs B_r. The code uses B_r = −∂ψ/∂r = `grad_r`.
- **N0:** L135-139 state the PFSS problem, but the code's default kernel is the open one. The notes never state the open problem.
- **N1:** The two Bjerknes forms disagree. L288 has |x| in the log's denominator, while L633-634 has |x′|. L632 puts 1/(4π) inside G, and L286/L298 put it outside as well. The code comment `greens.hpp:20-23` says a form with the wrong radius was "short by ln(r_t)" off the surface.
- **N1:** L294-304 call eq:greens_stable "equivalent" without showing it.
- **N3:** L487 labels the shifted-dipole B_r as `eq:tilted_dipole_Br`.
- **N4b:** L350 says "Voronoi cell mesh", but the code's weights are ⅓ of each incident spherical triangle (barycentric), not Voronoi areas. The N(n) convention (n=0 → 12) is offset by one from the code's `icos_levels` (1 → 12).
- **N5:** L707-711: the neglected-term estimate omits the sin γ Jacobian. L719-722: eq:psi_self_term drops the ∂ψ/∂n factor. (Historical: superseded method.)
- **N7:** L781-782: ê_θ has four components, and the sign of ê_φ is off. (Historical: superseded method.)

</details>

## Session log

- **2026-10-11/12 — Session 1 (survey).** Code map written. Tracer and benchmark committed on `benchmark`. Branch `reclaim` created and notes submodule added. Path approved, with N3 early and the tracer deferred.
  - Next: N0. Before next session, derive N0 on paper: both BVPs, the sign chain ∂ψ/∂n ↔ ∂ψ/∂r ↔ B_r, and whether the net flux must vanish.
