# Task: add a Y₄³ spherical-harmonic test case to the potential-field solver

## Context

You are working in the repository at

```
<TEST_DIR>/repo
```

(`<TEST_DIR>` is the directory containing this file. Everything below is relative
to `repo/` unless stated otherwise.)

This is a small C++17 solar potential-field solver. Read `docs.md` first — it
explains the namelist format, the module pipeline, and the current set of
initial conditions.

The short version: the code solves an exterior Neumann problem on the unit
sphere. `InitialCondsModule` sets `state.grad_r`, the radial field component
B_r = −∂ψ/∂r on the surface r = 1. `PotentialModule` then reconstructs the
scalar potential ψ everywhere on the surface from B_r by direct O(N²)
quadrature of a Green's-function boundary integral. `ExactPotentialModule` is
the ground-truth counterpart: instead of reconstructing anything, it writes the
known closed-form ψ straight into `state.potential`. Running the two pipelines
on the same grid and differencing the `potential` column is how we measure the
solver's error, and `run_convergence_ico.sh` + `plot/plot_convergence.py`
automate that over a sequence of refinement levels.

Right now the only test cases we have are dipoles: `dipole`, `tilted_dipole`,
`shifted_dipole`. All three are l = 1. That is a weak test — a degree-1 field is
smooth and large-scale, so it flatters the quadrature and it cannot detect
anything that goes wrong with the l-dependence of the kernel. Before I trust
this thing on real magnetograms (which have power out to l ~ 100) I want at
least one higher-degree, non-axisymmetric case in the suite.

## What I want

Add a new initial condition, selected in the namelist as

```
initial_conditions y43
```

whose boundary data is the **real spherical harmonic of degree l = 4, order
m = 3** — the cos(3φ) one, not the sine one, and not a complex harmonic.

The physics you need to get right:

- The sources are all *interior* to the unit sphere, so the exterior potential
  of a single harmonic of degree l behaves as ψ ∝ r^−(l+1) Yₗᵐ(θ, φ). The
  boundary condition the solver consumes is B_r = −∂ψ/∂r evaluated at r = 1,
  which is therefore **not** simply ψ|_{r=1} — there is a degree-dependent
  prefactor. Look at how `ic_dipole` and `exact_dipole` relate to each other for
  the l = 1 instance of exactly this relation, and generalise it.
- Use the same *unnormalised* convention the existing cases use: `dipole` is
  ψ = cos θ, i.e. the associated Legendre function with a unit coefficient and
  no 4π / (2l+1) / factorial normalisation, and no Condon–Shortley phase
  bookkeeping beyond whatever makes the two halves consistent with each other.
- Please express the result in the Cartesian coordinates that `SimState`
  actually stores (`state.x/y/z` on the unit sphere) rather than calling
  `acos`/`atan2` and evaluating trig — that is how the existing cases are
  written, it is faster, and it avoids the pole singularities. Put the
  θ/φ form in a comment so the next person can check it.

Concretely, the change has three parts:

1. **Boundary condition.** A new case in `InitialCondsModule` that fills
   `state.grad_r` with B_r for this harmonic, wired into the dispatch chain so
   that `initial_conditions y43` selects it and an unknown name still throws.

2. **Analytic ground truth.** The matching case in `ExactPotentialModule` that
   fills `state.potential` with the closed-form ψ for the *same* harmonic and
   the *same* normalisation, wired into its dispatch chain the same way, and
   with its error message updated so it no longer claims only three conditions
   are supported. Without this half there is nothing to compare the solver
   against, so it is not optional.

3. **Example namelists.** Mirror the existing dipole pair so the case is
   runnable out of the box — a solver namelist and an exact namelist, at least
   for the icosahedral grid (the lat-lon pair too if it is cheap). Follow the
   naming and structure of `namelist_ico.txt` / `namelist_exact_ico.txt`.

Also update the initial-conditions / exact-potential tables in `docs.md` so the
new case is documented alongside the others.

## Build and run

```bash
cd <TEST_DIR>/repo
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release   # build/ already exists and is configured
cmake --build build
./build/executables/potential_solver <namelist.txt>
```

The solver takes one argument, the namelist path (default `namelist.txt`), runs
the module pipeline listed under the `modules` key, and writes a CSV with
columns `x,y,z,area,potential,grad_r,grad_phi,grad_theta` to `output_file`.
No external dependencies; a C++17 compiler is all it needs.

A convergence sweep looks like this (it patches `icos_levels` and `output_file`
into temporary copies of the two namelists it points at):

```bash
./run_convergence_ico.sh 5 conv_y43
python3 plot/plot_convergence.py conv_y43     # prints an L_inf / L2 error table
```

Note that `run_convergence_ico.sh` hard-codes `namelist_ico.txt` and
`namelist_exact_ico.txt`; if your namelists have different names, either point
a copy of the script at them or drive the sweep by hand.

## Done looks like

- The project builds clean.
- `initial_conditions y43` runs end to end through both the solver pipeline
  (`icos_grid initial_conds potential output`) and the exact pipeline
  (`icos_grid initial_conds exact_potential output`) without throwing.
- **The correctness oracle:** on a fixed grid, the potential reconstructed by
  `PotentialModule` from your B_r must match the potential written by
  `ExactPotentialModule`, and the discrepancy must *decrease steadily as the
  icosahedral grid is refined* (levels 3 → 6, i.e. 162 → 10 242 points). A
  discrepancy that plateaus at some finite value no matter how fine the grid
  gets means the two halves disagree about the field — almost always a wrong
  constant factor between B_r and ψ — and is a failure, not a quadrature issue.
- The existing `dipole` / `tilted_dipole` / `shifted_dipole` cases still behave
  exactly as before.

Don't change the Green's function, the quadrature, or the grid modules; this is
purely about adding a new analytic test case on top of the machinery that is
already there.
