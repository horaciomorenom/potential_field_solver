# Task: add a source-surface (PFSS) kernel

## Working environment

The repository is at `repo/`. Work there and nowhere else.

```bash
cd repo
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release   # already configured; safe to re-run
cmake --build build
./build/executables/potential_solver namelists/solver/namelist_latlon_3d.txt
```

Run the solver **from the repo root** — namelist paths are relative to the
working directory. Output CSVs land in `outputs/<category>/`. Start by reading
`AGENTS.md` and `docs.md`; `docs.md` is the real specification of the numerics
and is expected to stay accurate.

## Background

This is a boundary-integral solver for the potential magnetic field of the Sun.
It solves the exterior Neumann problem: Laplace's equation for a scalar
potential ψ outside the unit sphere, with the radial field `B_r = -∂ψ/∂r`
prescribed on r = 1, and `B = -∇ψ` recovered from the analytically
differentiated kernel. Everything is evaluated by direct quadrature over the
surface sources — there is no volumetric mesh and no spherical-harmonic
transform of the boundary data.

The current kernel imposes **ψ → 0 as r → ∞**. That is an *open* current-free
model. It is not what coronal-connectivity work actually uses.

## What to implement

Add the **PFSS (potential field source surface)** boundary condition: the domain
is closed at a spherical *source surface* r = R_ss, on which the field is
constrained to be purely radial. Equivalently, with `B = -∇ψ`:

- ψ is harmonic in the shell `1 ≤ r ≤ R_ss`;
- Neumann data at the inner boundary: `-∂ψ/∂r = B_r` prescribed on r = 1
  (unchanged from today);
- Dirichlet data at the outer boundary: `ψ = 0` on r = R_ss, hence
  `B_θ = B_φ = 0` there.

R_ss is typically 2.5 solar radii; physically sensible values run about 1.5–3.5.

### Requirements

1. **One new namelist parameter.** `source_surface_radius`, a double, default
   `0`. A value of `0` (or negative) must select the existing open kernel — the
   historical behaviour, unchanged. A positive value selects PFSS with
   R_ss = that value.

2. **No change to the module list.** The source surface is a property of the
   Green's kernel, not of the pipeline. Every consumer of the kernel must pick
   it up automatically from the same parameter: the potential solve, the
   analytic field evaluation `B = -∇ψ`, and field-line tracing. A user switching
   an existing namelist to PFSS should only have to add one line — the `modules`
   key must not need editing, and no new module may be introduced.

3. **Field-line tracing must be consistent with it.** Above the source surface
   the field is radial by construction and the kernel is not defined, so
   reaching R_ss *is* the PFSS definition of an open line. The tracer's escape
   behaviour has to reflect that, and it must never step outside the domain.

4. **Extend the closed-form exact solutions.** `exact_potential` and
   `exact_tangential_field` currently emit the analytic open-kernel reference
   used to validate the numerics. They must emit the corresponding **PFSS**
   reference when a source surface is set, so a PFSS run can still be checked
   against ground truth rather than against nothing. Note that the radial and
   tangential components no longer share a single radial scaling — that
   splitting is precisely what drives `B_θ, B_φ → 0` at R_ss while `B_r` stays
   finite.

   Caveat: of the four supported boundary conditions, `shifted_dipole` is not a
   single harmonic about the origin and has **no** closed-form PFSS solution.
   Both exact modules must fail loudly for that combination rather than silently
   returning a wrong reference. `dipole`, `tilted_dipole` and `y43` are all
   single harmonics and do have one.

5. **Validate the configuration.** The kernel is undefined above the source
   surface, so a run with `r_max > R_ss` must be rejected with a clear error, as
   must `R_ss ≤ 1`. Reject rather than clamp.

6. **Do not regress the open path.** All 45 existing namelists must keep
   working, and the open-kernel results must be unchanged to roundoff (ideally
   bit-for-bit — the existing convergence studies are sensitive).

7. **Document it**: the parameter table and the numerics section of `docs.md`,
   and the parameter list in `AGENTS.md`. Add a namelist that exercises PFSS.

### What "correct" looks like

The defining, discretisation-independent property of a source-surface solution
is that the tangential field vanishes on it. On a run whose outermost shell sits
exactly at R_ss, `b_theta` and `b_phi` there — and ψ itself — should come out at
roundoff, not merely small. The open kernel cannot do this (it currently leaves
tangential field of order 3e-3 there on the y43 test case), so this is the check
that actually distinguishes a working implementation from a plausible-looking
one. Off the source surface, the existing accuracy ladder against the analytic
reference must be preserved: O(h²) surface potential, O(h) surface tangential
field, superalgebraic convergence off the surface.

Sanity limits worth confirming yourself: the boundary condition at r = 1 must
still be reproduced exactly, and R_ss → ∞ must recover the open kernel.

### Constraints

- C++17, no new third-party dependencies.
- The kernel bodies in `src/include/greens.hpp` are pure arithmetic (no I/O, no
  exceptions, no `std::` containers) so they can be tagged
  `KOKKOS_INLINE_FUNCTION` unchanged in a later port. Keep them that way.
- Anything you add must be as accurate as the existing kernel — double
  precision, not a low-order approximation. If your construction involves any
  kind of truncation, the truncation must be at machine precision and you must
  be able to demonstrate that it is.
- Keep the existing near-surface singularity-subtraction machinery working;
  think about whether the exact integral identities it relies on still hold.
- Performance: some extra cost is acceptable, but anything that depends only on
  the target radius should be computed once per target, not once per
  source–target pair.

Explain the derivation in code comments and in `docs.md`, including anything
that does *not* work out cleanly and why that is or is not a problem.
