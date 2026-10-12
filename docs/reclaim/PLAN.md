# Reclaim plan — potential_field_solver

**Where things live**
- The reclaim document is your own notes, in the submodule `docs/reclaim/notes`.
  **That submodule is the canonical copy.** You work there, and its `origin` is the Overleaf
  project, which is where your advisor reads it. The old Dropbox clone (`#magnetogram/#notes`)
  is stale: it was 66 commits behind Overleaf. Don't edit it.
  - **Sync loop:** `git -C docs/reclaim/notes pull` before working, and `git push` after.
    Then commit the moved submodule pointer in this repo (`git add docs/reclaim/notes`).
- The rest of the repo (`notes/*.md`, `notes/surface_convergence.tex`, the derivations in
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

Size is in sittings. "Notes" means what `docs/reclaim/notes/main.tex` (at 1567452, Overleaf HEAD on 2026-10-12) already has for that node.

### N0 — Problem, assumptions, units  *(1)*
- **Code:** `structs.hpp:17-31` (monopole, R_ss), `boundary_conds_module.cpp` header comments, `greens.hpp:119-131`
- **Derive:**
  - the BVP for the open case (decay at ∞) and the PFSS case (ψ(R_ss)=0);
  - the sign convention linking ∂ψ/∂n, ∂ψ/∂r and B_r;
  - whether either problem needs a condition on the net flux ∮B_r dS, and so whether monopole removal is a mathematical requirement or a physical choice;
  - units and scalings (r in R_sun; B in map units; ψ in?).
- **Notes:** §Solar Magnetic Fields (eq:laplacian → eq:bc_outer) and §Integral Equation Formulation (eq:bvp_laplace → eq:bvp_outer, the mixed problem on 1 < |x| < R_SS) state the PFSS problem. G = G_N + G_SS is introduced there. The open problem appears only implicitly, as the one G_N solves. Net flux is not discussed.
- **Prereqs:** none
- [ ] Predict [ ] Transcribe [ ] Derive [ ] Check [ ] Reconcile [ ] Hand check [ ] Evidence [ ] Explain back [ ] Close

### N1 — Open kernel G  *(1–2)*
- **Code:** `greens.hpp:53-62`
- **Derive:**
  - the series G = Σ(2l+1)/(l+1) P_l(u) r^{-(l+1)} from the BVP;
  - the closed form 2/R + ln((R+r−1)/(R+r+1)) and its equivalence to Bjerknes;
  - the singular behaviour as R → 0.
- **Notes:** eq:bjerknes is cited (Koshlyakov–Smirnov–Gliner p. 351), not derived. **Appendix A (appendix:greens_stable) derives eq:greens_stable from Bjerknes.** Still missing: the series form from the BVP, and the singular behaviour.
- **Prereqs:** N0
- [ ] Predict [ ] Transcribe [ ] Derive [ ] Check [ ] Reconcile [ ] Hand check [ ] Evidence [ ] Explain back [ ] Close

### N2 — Kernel gradient and exact moments  *(1)*
- **Code:** `greens.hpp:85-102, 274-277`; `field_eval.hpp:39-44, 181`
- **Derive:**
  - ∇ₓG;
  - ∮G dS = 4π/r;
  - ∮∇ₓG dS = −4πx/r³;
  - the exterior limit vs the principal value at r = 1.
- **Notes:** §Summary of Changes states ∇_t G and ∮G dS′ = 4π/|x|, without derivation.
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
- **Notes:** §Summary of Changes sketches the subtraction. Its final formula has the code's structure, and it gives an O(h²) argument. §Self-term derives the **superseded** spherical-cap self-term, which the code replaced in 09b0905.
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
- **Notes:** §Summary of Changes states G_ss as G minus a truncated series. It is not derived, and the choice of L is described only qualitatively.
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
- **D2 (open).** Where should reclaim content go inside the notes repo: new sections in `main.tex`, or a separate `reclaim.tex` with `\input` files that shares the preamble? Either way it reaches Overleaf, because the whole repo syncs.
- **D3 (decided 2026-10-12).** The submodule is the canonical copy of the notes, pushed to Overleaf. The Dropbox clone is retired.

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

Line numbers refer to `docs/reclaim/notes/main.tex` at 1567452.

- **N0:** The inner boundary condition is stated three times: L139 (eq:bc_inner), L251 (eq:bvp_inner, with n̂ = −r̂ from L249), and L299. Are all three consistent with each other, and with the code's ψ = +(1/4π)∮ B_r G dS (`grad_r` = B_r)?
- **N0:** The code's default kernel is the open one. The notes state only the PFSS problem (L246-253).
- **N1:** eq:bjerknes_form (L608-610, in the superseded self-term section) has |x′| in the log's denominator and 1/(4π) inside G. eq:bjerknes (L271) has |x| and no 1/(4π). The code comment `greens.hpp:20-23` says a form with the wrong radius was "short by ln(r_t)" off the surface.
- **N3:** L463 labels the shifted-dipole B_r as `eq:tilted_dipole_Br`.
- **N4b:** L326 says "Voronoi cell mesh", but the code's weights are ⅓ of each incident spherical triangle (barycentric), not Voronoi areas. The convention at L323 (n=0 → 12) is offset by one from the code's `icos_levels` (1 → 12).
- **N5:** L824: the first line equates a B_r-weighted integral over ΔS_i to the *unweighted* moment 4π/|x| minus a B_r-weighted remainder. Check what is weighted by what.
- **N5:** L837-839: "[(B_r)_j − (B_r)_i] G_ij ~ O(1)" is offered as proof that the integrand is continuous, which then gives O(h²) from the midpoint rule. Is bounded the same as continuous here? If it isn't, where does O(h²) come from?
- **N5 (historical):** L682-686: the neglected-term estimate omits the sin γ Jacobian. L695-698: eq:psi_self_term drops the ∂ψ/∂n factor.
- **N7 (historical):** L757-758: ê_θ has four components, and the sign of ê_φ is off.
- **N8:** L814: compare the denominator of the correction with `greens.hpp:146`, term by term.

</details>

## Session log

- **2026-10-11/12 — Session 1 (survey).** Code map written. Tracer and benchmark committed on `benchmark`. Branch `reclaim` created and notes submodule added. Path approved, with N3 early and the tracer deferred.
  - The submodule was made canonical, with origin = Overleaf, and fast-forwarded 66 commits to Overleaf HEAD 1567452. It compiles cleanly.
  - The 3 untracked images in the Dropbox clone were not carried over: `pfss_domain.png`, `fieldlines_cr2077_pair_captioned.png`, `convergence_3d_pfss_dipole_gl_btan.png`. None are referenced by `main.tex`.
  - Next: N0. Before next session, derive N0 on paper: both BVPs, the sign chain ∂ψ/∂n ↔ ∂ψ/∂r ↔ B_r, and whether the net flux must vanish.
