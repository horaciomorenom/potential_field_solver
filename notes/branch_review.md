# Branch review: `dipole-pfss-fieldlines` vs `main`

A reading guide to everything on this branch that `main` does not have.
15 commits, ~5900 insertions / ~520 deletions across 98 files.

Order below is *conceptual*, not chronological — read it top to bottom and each
section only depends on the ones above it. Each section says what changed, why,
where to look, and what to check if you want to be sure you believe it.

```
git diff main...HEAD -- <path>      # the diff for any one file
git log main..HEAD --reverse        # the commits, oldest first
```

---

## 0. One-paragraph summary

`main` was a boundary-integral solver for the scalar potential on the unit
sphere only, with `psi -> 0` at infinity. This branch does four things:
extends evaluation off the surface onto a stack of shells (§2), fixes the two
accuracy defects that were limiting it (§3), adds the magnetic field and
field-line tracing as first-class outputs computed from the *differentiated*
kernel rather than by finite differences (§4, §5), and replaces the open
boundary condition with a real PFSS source surface (§6). §7 is the CR2077
science run and the pfsspy cross-validation; §8 is plotting/driver
infrastructure; §9 is the list of things worth double-checking.

---

## 1. Commit map

| Commit | Subject | Section |
|---|---|---|
| `3630298` | Add 3-D radial grid and fix the Green's function off-surface | §2 |
| `09b0905` | Add singularity subtraction and a Gauss-Legendre grid | §3 |
| `1afb163` | Write CSV at full double precision | §3.3 |
| `497eac5` | Run the convergence ladder to 452x226 and correct two claims | §3.4 |
| `24a8bfd` | Add a standalone write-up of the singularity-subtraction trick | §3 |
| `29b8563` | Fix MagnetogramModule leaving n_surface unset | §2.3 |
| `2107ed0` | Add magnetic field-line tracing (fieldline_trace module) | §5 |
| `c68aa36` | Replace tangential_field with a b_field module | §4 |
| `490329b` | Plot B_r convergence on the 3-D grid; fix `--field` | §8 |
| `3c09ae1` | Add `--exclude-surface` to plot_convergence_3d | §8 |
| `11eb3bf` | Add a source-surface (PFSS) kernel | §6 |
| `043fa5d` | Add PFSS field-line figures for CR2077 | §7 |
| `8bb1cba` | Regenerate PFSS CR2077 field lines on the map's native grid | §7 |
| `827077e` | Document the CR2077 PFSS field-line run | §7 |
| `f7a2bd9` | Validate the PFSS kernel against pfsspy | §7 |

---

## 2. The 3-D extension (`3630298`)

**Idea.** Sources stay on `r = 1`. Only the *evaluation points* move outward.
So this is an evaluation change, not a new discretization — there is no volume
mesh anywhere in this solver.

**Files.**
- `src/include/grid3d.hpp` (new, 31 lines) — a single function, `idx3(k, i, n_surface) = k*n_surface + i`. Shell-major. Deliberately the *only* place the flattening is written down, so a Kokkos `View<double**>` can later be swapped in with unspecified layout.
- `src/include/modules/radial_grid_module.hpp` + `src/modules/radial_grid_module.cpp` (new) — builds `state.radii`, resizes the 3-D arrays. Node-centred: `r_0 = 1` exactly, so shell 0 reproduces the surface-only solve bit-for-bit.
- `src/include/structs.hpp` — `RunConfig` gains `n_radial`, `r_max`, `radial_grid_type`; `SimState` gains `radii`, `n_radial`, and `potential` becomes length `n_radial * n_surface`.
- `src/modules/output_module.cpp` — one CSV per shell (`<stem>_r000.csv`, …) plus a `<stem>_shells.txt` manifest of `k radius file`. With `n_radial <= 1` it writes exactly the old single file.

**The kernel bug this fixed.** Two separate problems in `green_function`:

1. The second logarithm used `r_s` where the derivation gives `r_t`. Identical
   on the surface (`r_s = r_t = 1`), so the surface solver was never wrong —
   but off-surface it is short by `ln(r_t)`.
2. The two-logarithm form is *unusable* off the surface: at `cos(gamma) = 1`
   both logarithms diverge and the difference evaluates to `NaN`. Substituting
   `s = 1 - cos(gamma)` and rationalising gives

   ```
   G = 2/R + log( (R + r_t - 1) / (R + r_t + 1) )
   ```

   which is finite everywhere, better conditioned, and needs no dot product.
   This is the form in `src/include/greens.hpp:53`.

**Backwards compatibility.** `n_radial = 1` is the default, so every namelist on
`main` is unaffected. Worth confirming yourself if you care (see §9).

**Side fix (`29b8563`).** `MagnetogramModule` set `point_count` but never
`n_surface`, so any pipeline built on the magnetogram grid alone wrote zero-row
CSVs. One line.

---

## 3. Accuracy at the source surface (`09b0905`, `1afb163`, `497eac5`)

This is the most important physics/numerics section on the branch. There is a
standalone write-up in **`notes/singularity_subtraction.md`** (226 lines,
readable without the rest of the repo — its §6 covers the scalar/vector split
of §4.2 below) and a longer LaTeX analysis in
**`notes/surface_convergence.tex/.pdf`**. Read those two before the code.

### 3.1 Singularity subtraction

The kernel has an exactly known zeroth moment. `G` is diagonal in spherical
harmonics with multiplier `(2l+1)/[(l+1) r^(l+1)]`, and `int(P_l dS) = 4 pi
delta_{l0}`, so

```
int_{S^2} G(x_t, y) dS(y) = 4*pi / r_t          (exactly)
```

Add and subtract a locally constant density anchored at the nearest source
`i*`, and evaluate the constant part with that identity instead of with the
quadrature:

```
sum_{j != i*} (g_j - g_i*) G_j A_j  +  g_i* * (4*pi/r_t)
```

**The key insight, and the thing most people get wrong:** the O(h) error was
never the self cell (which was already analytic) — it is the *ring of near
neighbours*. Quadraturing the kernel alone gives `4*pi - 0.54` at N = 3200, a
13% error converging as O(h).

Because subtraction replaces an approximation rather than adding one, the
spherical-cap `self_potential()` was **removed** entirely.

**Result:** surface rate 1.0 → 1.95 (asymptotic). Every analytic case in the
repo improved by 80–758x.

**Where it is applied — and this is subtle, see §4.2:** in the *scalar* solve
only within `r_t - 1 < h`, `h = sqrt(4 pi / N)`. Farther out it *hurts*: the
constant-density sum is itself poorly resolved at moderate radius, while the
oscillatory `B_r` lets aliasing errors cancel. Crossover verified
resolution-independent at N = 512, 1152, 2048. Predicate:
`use_subtraction()` at `src/include/greens.hpp:116`.

### 3.2 Gauss-Legendre grid

`grid_type gauss_legendre` in `src/modules/latlon_grid_module.cpp`.

Despite equiangular nodes, `"uniform"` is **not** Gauss-Legendre — it is the
midpoint rule with the Jacobian folded into the weight, and it integrates
neither a constant nor a degree-2 harmonic exactly. At Ntheta = 16 the weights
miss `4 pi` by 2e-2.

**Order of operations matters:** a better rule alone achieves *nothing*,
because the O(h) singular error dominates the O(h²) quadrature error. GL
without subtraction performs identically to uniform. Together they give third
order: 5.27e-5 at N = 3200 vs 3.14e-2 originally (596x).

### 3.3 CSV precision (`1afb163`)

Output was 10 significant digits. Off-surface the solver is accurate to ~1e-15
relative, so convergence studies were bottoming out on **print quantisation**,
not on solver error. Now `max_digits10` (17), so every value round-trips.
Computed values are unchanged; only the printed precision moved.

### 3.4 Two claims that were wrong and got corrected (`497eac5`)

Both were artefacts of reading a truncated convergence ladder (stopping at
N = 3200). Ladder now runs to N = 102152 (452 x 226).

1. The uniform grid's far field does **not** stall near 1e-13 (first blamed on
   output precision, then on midpoint-rule error). It keeps descending to
   1.5e-17. What differs from GL is the *rate*: GL is at roundoff by N ~ 800,
   uniform needs N ~ 51200 — 64x the points, ~4000x the work, for the same
   far-field answer. **That**, not the 14x at the surface, is the real argument
   for the better quadrature rule.
2. Surface rates of 1.83 and 2.95 were low-N readings. At N = 102152 they
   settle at 1.95 and 2.99 — the O(h²) and O(h³) the analysis predicts.

**Lesson worth internalising:** both rates approach their asymptote *slowly
from below*. These studies need N well past 1e4 before a measured rate means
anything.

---

## 4. `b_field` replaces `tangential_field` (`c68aa36`)

**What changed.** Compute all three components of `B = -grad(psi)` directly
from the boundary integral with the kernel differentiated with respect to the
*target*, instead of solving for `psi` and finite-differencing it.

- **Deleted:** `src/modules/tangential_field_module.cpp`, `src/include/modules/tangential_field_module.hpp` (170 lines).
- **Added:** `src/modules/b_field_module.cpp`, `src/include/modules/b_field_module.hpp`, `src/include/field_eval.hpp`.
- `SimState` gains `b_r` / `b_theta` / `b_phi`, 3-D, indexed by `idx3`.

**Why `b_*` is separate from `grad_r`:** `grad_r` is the *input boundary data*
the integral sums over. Overwriting it would destroy the sources mid-solve and
break the tracer downstream. On shell 0 the two should agree to quadrature
accuracy — that is a useful check, not a redundancy.

### 4.1 The `r = 1` case in `eval_B`

Skip the coincident source (its subtracted value is zero) and use the
exterior-limit vector moment `-4*pi*x`. Its missing `-2*pi` against the
principal value **is exactly the jump in `d(psi)/dr` across the surface** — so
this returns the exterior limit, which is what you want.

Subtraction is *mandatory* there, not optional: the tangential part of the
`-2d/R^3` singularity is a `2/R^2` Cauchy kernel, divergent under plain
quadrature, and only the O(R) factor `(g_j - g_i)` tames it to an integrable
`~1/R`.

### 4.2 Subtraction became unconditional for B (`f7a2bd9`) — read this one carefully

The near-band predicate `use_subtraction()` is **scalar-only**. The argument
behind the crossover (§3.1) is specific to the scalar kernel; the *vector*
moment is exact and smooth at every radius, so the mechanism has no analogue
and subtraction never loses. Measured, at N = 12800, PFSS R_ss = 2.5, dipole:

| (r-1)/h | 1.2 | 1.6 | 6.0 | 16.0 | 32.0 | 47.9 (= R_ss) |
|---|---|---|---|---|---|---|
| gain | 700x | 303x | 37x | 12x | 7.8x | 7.2x |

Reusing the scalar predicate for B had left B **discontinuous across
`r = 1 + h`** — a 700x jump in `B_r`, growing like `1/h` with resolution,
sitting exactly where a pfsspy-matched radial grid puts its first shell and
where the tracer seeds by default. That bug is why the field is now O(h²) at
every radius. `eval_B` also lost its `h` parameter entirely as a result.

### 4.3 The honest trade-off

`b_field` is **worse** than the finite differences it replaced in exactly one
place: **tangential components on the surface** are O(h) (the classical rate
for a Cauchy PV integral under constant-density subtraction), where the FD
module was O(h²) and 40x more accurate at N = 51200 on `uniform`, 8x on
`icosahedral`.

It wins everywhere else, and the FD module could not do most of the job at all:
- did not converge on `uniform_cos_theta` at all (1.4e-1, rate 0.02)
- could not run on `gauss_legendre` (its FDs hardcode `dtheta = pi/Ntheta`)
- gave nothing off the surface, nothing for `B_r`
- required the potential solve first

Measured for `b_field` (y43): off-surface relative L2 of the full B vector is
6.7e-14 at r = 1.21 and 8.7e-15 at r = 2.5 (N = 51200). `B_r` on shell 0 is
exact to 3e-15 and **does not degrade with N** — the radial part of `grad_t G`
vanishes identically when source and target are both on the unit sphere, so
`B_r` there reduces to the moment term, i.e. to the boundary data itself.

### 4.4 Pipeline consequence

`b_field` needs only the surface sources, so
`<grid> radial_grid boundary_conds b_field output` runs **with no potential
solve at all** (`namelists/solver/namelist_bfield_direct.txt`).
`output_module` therefore tolerates an empty potential vector, and sources the
existing `grad_*` CSV columns from `b_*` when present — so no plotting script
needed changing.

---

## 5. Field-line tracing (`2107ed0`)

**Files:** `src/modules/fieldline_module.cpp`, `src/include/modules/fieldline_module.hpp`, and `src/include/greens.hpp` (moved verbatim out of `potential_module.cpp` — solver output verified byte-identical after the move).

- Fixed-step **RK4** on `dx/ds = ±B/|B|`, both directions from each seed, OpenMP-parallel over lines.
- Seeds: uniform `theta x phi` grid, or flux-weighted over the strongest-`|B_r|` surface points.
- Statuses: `closed` / `open` / `truncated` / `null_point`.
- Auto-derived defaults from `h = sqrt(4 pi / N)`: `r_seed = 1 + h`, `step = 0.25h`, `r_end = 1 + 0.5h`.
- Output: polyline CSV plus a per-line manifest.

**Validation against the exact dipole:** invariant `L = r/sin²(theta)` conserved
with second-order drift (2.3e-2 at N = 800 → 7.1e-4 at N = 51200), `phi` drift
at machine epsilon, pointwise B median error 4.1e-5 at N = 51200, and
open/closed statuses matching the analytic apex criterion **exactly**.

`plot/plot_fieldlines.py` does **per-vertex occlusion culling**, recomputed on
rotation, because matplotlib depth-sorts whole artists and would otherwise hide
lines passing in front of the sphere.

---

## 6. The PFSS source surface (`11eb3bf`) — the headline change

`main` imposed `psi -> 0` at infinity: a current-free *open* model, **not** the
boundary condition any coronal-connectivity application assumes.
`source_surface_radius` now closes the domain at `r = R_ss` with
`B_theta = B_phi = 0`.

**The multiplier**

```
M_l(r) = [ R_ss^(2l+1)/r^(l+1) - r^l ] / [ l + (l+1) R_ss^(2l+1) ]
```

has **no elementary closed form** as a summed kernel. But its *difference* from
the open multiplier converges geometrically at rate `r/R_ss²`, so the kernel is
implemented as the existing closed form **plus a correction series**, truncated
at `L = ceil(39 / ln(R_ss²/r))` — 22 to 43 terms at `R_ss = 2.5`.

Note what is being truncated: a smooth analytic remainder, at machine
precision. **Not** the boundary data. The full-resolution magnetogram still
enters untruncated.

**Two properties keep the rest of the solver untouched:**
1. The correction is analytic throughout `1 <= r <= R_ss`, so all singular
   behaviour stays in the open kernel and singularity subtraction carries over
   verbatim.
2. The vector moment is **unchanged** — the `-1/R_ss` offset differentiates
   away. Only the scalar moment moves: `4*pi/r_t -> 4*pi*(1/r_t - 1/R_ss)`.

**Numerical care:** textbook forms of `C_l` and `C_l'` overflow past `l ~ 350`.
Both are evaluated from a multiplicative recurrence in `q = R_ss^-(2l+1)` that
stays bounded and underflows gracefully. Verified against the textbook forms to
4e-15 relative. See `ss_lmax` / `SourceSurface` / `ss_init` / `ss_multiplier` /
`green_moment` at `src/include/greens.hpp:191-280`.

**Validation (all five):**
- `G_ss(R_ss, u)` vanishes identically → `psi` and both tangential components are exactly zero on the outermost shell: 2e-18 / 9e-18 / 1e-17 against `B_r = 5.9e-3`. This also confirms the truncation length is sufficient.
- Against the analytic PFSS reference (y43, uniform): same ladder as the open kernel.
- `source_surface_radius 1e6` reproduces the open solve to 3e-15 off-surface.
- Traced dipole open/closed boundary lands between 50.5° and 51.5°, bracketing the analytic PFSS cusp at 50.64°.
- 44 of 45 existing namelists bit-identical. `namelist_latlon_3d` differs by ≤8.3e-17 absolute; with `-ffp-contract=off` it too is bit-identical, so that delta is FMA contraction in the restructured loop, not a behaviour change.

`exact_potential` and `exact_tangential_field` carry the `M_l` scaling so PFSS
runs have ground truth. **`shifted_dipole` throws** under PFSS rather than
emitting a wrong reference — it is not a single harmonic about the origin and
has no closed-form PFSS solution.

The tracer takes `R_ss` as its escape radius: reaching it *is* the PFSS
definition of an open line.

---

## 7. CR2077 and the pfsspy cross-validation (`043fa5d`, `8bb1cba`, `827077e`, `f7a2bd9`)

**`notes/pfss_cr2077_run.md`** (377 lines) is the solver-agnostic specification
of the run: model, GONG map and its FITS geometry, the 1:1 CEA-to-grid mapping,
every derived tracing length with the rule that produced it, both seed sets,
and the resulting counts. Written so someone else can reproduce it in a
different code — so it flags the things that shift results without being
physics.

**The native-grid fix (`8bb1cba`) is worth noting.** The first version used
`magnetogram_interp` (bilinear onto a 40000-point equal-area grid). The
`magnetogram` module instead builds the quadrature grid *directly at the CEA
pixel centres* — the projection is uniform in sine-latitude, so a 360 x 180 map
maps 1:1 onto an equal-area grid with **no remapping loss**. N = 64800.

The interpolation had been measurably smoothing the boundary data:

| quantity | interpolated 141x282 | native 360x180 |
|---|---|---|
| max \|B_r\| | 37.33 G | 44.73 G |
| unsigned flux | 17.43 | 18.66 |

Topology is unchanged where it should be: grid seeding gives 125 closed / 67
open on **both** grids. Flux seeding moves (175/25 → 184/16) because "the 200
strongest `|B_r|*A` points" selects different physical locations on a different
grid — not because the field changed. **Uniform seeding is grid-stable;
flux-weighted seeding is not.**

**`pfsspy_cr2077.py`** (612 lines, new, repo root) recreates the run with
pfsspy's finite-difference PFSS solver and writes field lines in the *same CSV
format* the `fieldline_trace` module emits. The notes' RK4 is reimplemented in
the script rather than using pfsspy's tracer, so integrator, step size, seed
radius, footpoint radius, escape radius, step budget and null threshold are all
identical — **the only thing that differs between the two runs is how B is
computed**, which is the point.

Agreement as run: uniform 12 x 16 gives 125 closed / 67 open, identical, and
line-for-line — all 192 statuses agree at `--nrho 120`. At `--nrho 60` one line
near the open/closed boundary fails to close, so the *radial* mesh, not the
horizontal one, is what limits pfsspy here. Flux 200 gives 184/16, also
identical, but only once the step budget is raised to `--max-steps 60000`.

**The `log` radial grid (`f7a2bd9`)** exists for this comparison.
`radial_grid_type log` places shells uniformly in `rho = log(r)`, which is
pfsspy's own mesh, so with `r_max = R_ss` and `n_radial = nrho + 1` the shells
land **exactly** on pfsspy's radial nodes and the comparison carries no radial
interpolation error. A coarser exact match works whenever `(n_radial - 1)`
divides `nrho`. The last shell is set from `r_max` directly rather than from
`exp((n-1)*drho)` so the top of the domain is exact.

---

## 8. Tooling, plots, docs

**Driver:** `run_convergence_3d.sh` (new, 189 lines). Now takes
`<max_steps> [output_dir] [grid_type] [bc] [r_ss]`. Refines the surface as
`Ntheta = round(5*sqrt(2)^(step-1))`, `N = 2*Ntheta²`.

**Plot scripts (new):**
- `plot/plot_convergence_3d.py` — two panels: convergence per shell, and error vs radius per resolution. Surface shell drawn black/dashed because it is the *singular* case, not the first step of a ramp. `--exclude-surface`, `--exclude-outer`. The right panel's 12-entry legend became a log colourbar ("N is a magnitude, not an identity"). The reference-slope guide is anchored on the outermost *converging* shell and suppressed when nothing converges, so it can never imply a rate that does not exist.
- `plot/plot_fieldlines.py` — 3-D lines with occlusion culling; `--source` names the producing code in the title (two runs of the same seeds are otherwise indistinguishable).
- `plot/plot_fieldlines_pair.py` — two traces side by side, shared camera/limits/legend.
- `plot/plot_field_agreement.py` — four panels off `field_agreement.csv`: direction difference vs field strength, `|B|` relative difference vs radius, CDF of direction difference, per-line trace separation.
- `plot/merge_fieldlines.py` — concatenates field-line CSVs, offsetting `line_id` and merging manifests, so a mixed seeding reads as one run. **Input order matters:** pass runs in the same order the other solver seeded them and the `line_id`s line up, which is what makes the per-line comparison meaningful.

**Docs:** `docs.md` (+660), `scripts.md` (+99), `plot/plot.md` (+35),
`kokkos.md`, `AGENTS.md`. Namelists: 49 files, +447.

---

## 9. Things to verify yourself

Ranked by how much they'd cost you if wrong.

1. **The unconditional-subtraction change (§4.2) is recent and reverses an earlier decision.** The scalar solve still uses the band; B no longer does. Convince yourself the asymmetry is real — the claim is that the vector moment is exact at every radius while the scalar constant-density sum is not. If that argument is wrong, the scalar solve is leaving accuracy on the table off-surface.
2. **The PFSS truncation length `L = ceil(39/ln(R_ss²/r))`.** The 39 is a machine-precision budget. It is validated *indirectly* (via `psi = 0` at `R_ss` to 2e-18). Worth re-deriving; it is the one magic constant in the kernel.
3. **`b_field` is O(h) for tangential components on the surface** and that is a genuine regression vs the deleted FD module in that one spot (§4.3). If any downstream science needs surface `B_theta`/`B_phi` specifically, this matters.
4. **Stale comment:** `src/include/structs.hpp:25` still reads `radial_grid_type = "uniform"; // reserved: uniform_log, ...` — `log` is implemented now, and it is spelled `log`, not `uniform_log`.
5. **`point_count` and `n_surface` both exist in `SimState`** and are documented as mirrors. That is a duplication waiting to desync — it already caused `29b8563`. Worth collapsing to one.
6. **Backwards compatibility claims are checkable:** re-run every namelist on `main`'s binary and on this one and diff the CSVs. The commits claim 44/45 bit-identical with one FMA-contraction delta; that is a five-minute script.
7. **Rates measured below N ~ 1e4 are not asymptotic** (§3.4). Any number in the docs quoted from a short ladder should be treated as provisional.
8. **`pfsspy_cr2077.py` lives in the repo root** and is the only Python at that level. Probably belongs in `scripts/` or `plot/`.
