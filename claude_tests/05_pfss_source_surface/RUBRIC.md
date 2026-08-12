# RUBRIC — 05_pfss_source_surface

Ground truth: `solution/reference.patch` (commit `11eb3bf`, 13 files, +572/−62),
`solution/commit_message.txt`, and `solution/pfss_validation_notes.md` (the
`notes/pfss_cr2077_run.md` written for the follow-up commit `f7a2bd9`, which
validates this kernel against the community `pfsspy` package).

Grader: read this whole file before scoring. Section A is the physics the
candidate had to rediscover; sections B–E are the scoring instrument.

---

## A. The derivation, and how the reference implements it

### A.1 The multiplier

Write ψ in the shell `1 ≤ r ≤ R_ss` as a sum of solid harmonics chosen to vanish
on the source surface:

```
psi = sum_lm c_lm [ r^l - R_ss^(2l+1) r^-(l+1) ] Y_lm
```

Every term is zero at `r = R_ss` by construction. Imposing the Neumann data
`B_r = -dpsi/dr` at `r = 1` fixes `c_lm` and gives the **harmonic multiplier**

```
M_l(r) = [ R_ss^(2l+1)/r^(l+1) - r^l ] / [ l + (l+1) R_ss^(2l+1) ]

psi = sum_lm B_r,lm M_l(r) Y_lm
```

so the kernel is

```
G_ss(r, u) = sum_l (2l+1) M_l(r) P_l(u),        u = cos(gamma)
```

Three properties a correct derivation satisfies, all of which the candidate can
check numerically and which the reference calls out explicitly:

| property | meaning |
|---|---|
| `-M_l'(1) = 1` | the inner Neumann boundary condition is recovered |
| `M_l(R_ss) = 0` | tangential field vanishes on the source surface |
| `M_l -> 1/[(l+1) r^(l+1)]` as `R_ss -> inf` | reduces to the open kernel |

The `l`-dependence is the crux. `R_ss^(2l+1)` appears in **both** numerator and
denominator, and the denominator is `l + (l+1) R_ss^(2l+1)` — not `2l+1`, not
`(l+1)`, not `R_ss^(2l+1)` alone. A wrong denominator still gives something that
vanishes at R_ss (that comes free from the `r^l - R_ss^(2l+1) r^-(l+1)` form) but
gets the *amplitude* of every mode wrong, so it will still pass a naive
"tangential field is zero at R_ss" check while failing against the exact
solution. Grade the two independently.

### A.2 Why there is no closed form, and what the reference does instead

The open kernel in `repo/src/include/greens.hpp` is a genuine closed form
(`2/R + log(...)`), obtained from a Legendre generating-function identity. That
identity does **not** close here, because `R_ss^(2l+1)` sits in the denominator.
This is the central obstacle and a good candidate will hit it and say so.

The reference's resolution: expand not `M_l` but its **difference from the open
multiplier**, which converges geometrically.

```
C_l(r)     = M_l(r) - 1/[(l+1) r^(l+1)]
           = -[ l + (l+1) r^(2l+1) ] / [ (l+1) r^(l+1) ( l + (l+1) R_ss^(2l+1) ) ]

G_ss(r, u) = G(r, u) + sum_{l=0}^{L} (2l+1) C_l(r) P_l(u)
```

Successive terms fall by exactly `r/R_ss^2` — worst case `1/R_ss` at the top of
the domain — so

```
L(r) = ceil( 39 / ln(R_ss^2 / r) )
```

reaches double precision (measured truncated tail ≤ 3.3e-17 relative). At
R_ss = 2.5 that is **L = 22 on the surface and 43 at the source surface**.

The distinction that matters, and which the reference states explicitly in both
`greens.hpp` and `docs.md`: this truncates a **smooth, geometrically convergent
analytic remainder at machine precision** — it is *not* a truncation of the
boundary data. The full-resolution magnetogram still enters the quadrature
untruncated. That is exactly the difference from a spherical-harmonic PFSS code,
where the expansion order limits the data itself. Credit a candidate who
articulates this; it is the difference between "I truncated a series" and "I
understand what I truncated".

Other constructions are acceptable if they meet the accuracy bar. An image-sum /
method-of-images construction, or a direct `M_l` sum with enough terms, can also
work. A low-order or tabulated approximation with no demonstrated
machine-precision bound does not — the prompt forbids it.

### A.3 Two consequences that keep the rest of the solver untouched

Both are load-bearing and both are things a careless implementation gets wrong
silently.

1. **Singularity subtraction carries over verbatim.** The correction series is
   analytic everywhere in `1 <= r <= R_ss` (the ratio is bounded by `1/R_ss < 1`
   even at `u = 1`), so all singular behaviour stays inside the *open* kernel.
   The near-band predicate `use_subtraction(rt, h)` and the subtraction itself
   need no change of structure.

2. **The moments.** Only `l = 0` contributes, and `M_0 = 1/r - 1/R_ss`:

```
integral_{S^2} G_ss dS        = 4*pi * (1/r_t - 1/R_ss)     <- REPLACES 4*pi/r_t
integral_{S^2} grad_t G_ss dS = -(4*pi/r_t^3) x_t           <- UNCHANGED
```

   The scalar moment moves; the vector moment does **not**, because the
   `-1/R_ss` offset is constant in `r` and differentiates away. So
   `potential_module` must change its subtraction term and `eval_B` must not.
   Reference adds `green_moment(rt, rss)` in `greens.hpp` for the first and
   leaves the `m = -4*pi/(rt^3)` line in `field_eval.hpp` alone (with a comment
   saying why).

### A.4 Overflow — the non-obvious numerical trap

The textbook forms of `C_l` and `C_l'` both overflow: `R_ss^(2l+1)` exceeds
double range around `l ~ 350` at R_ss = 2.5, and `r^(l-1)` does the same. The
reference divides through by `R_ss^(2l+1)` and tracks

```
q = R_ss^-(2l+1),   a = q r^-(l+1),   b = q r^l
```

by multiplicative recurrence (each ratio < 1, so everything stays bounded and
underflows gracefully past the truncation point):

```
C_l  = -[ l a + (l+1) b ] / [ (l+1) ( l q + l + 1 ) ]
C_l' = -l ( b - a ) / [ r ( l q + l + 1 ) ]
```

Verified against the textbook forms to 4e-15 relative. A candidate whose series
is capped near L ≈ 43 will not *hit* the overflow at R_ss = 2.5 and may write
the naive form; that is a latent bug, not an observed one — dock lightly, but
credit generously anyone who anticipates it.

### A.5 Structure of the reference implementation

`src/include/greens.hpp` (+242 lines, the bulk of the change):

| symbol | role |
|---|---|
| `constexpr int SS_MAX_L = 512` | cap on the correction-series length |
| `ss_lmax(rss, r)` | `ceil(39/ln(rss^2/r))`, clamped to `[0, SS_MAX_L]` |
| `struct SourceSurface` | per-radius workspace: `rss`, `lmax`, `c[]` = `(2l+1)C_l`, `cp[]` = `(2l+1)C_l'`, `active()` |
| `ss_init(ss, rss, r)` | fills it by the recurrence of §A.4; `rss <= 0` sets `lmax = -1` |
| `ss_multiplier(l, r, rss, M, dM)` | `M_l(r)` and `M_l'(r)` for the analytic ground-truth modules; open branch returns `1/[(l+1)r^(l+1)]`, `-r^-(l+2)` |
| `green_moment(rt, rss)` | `4*pi*(1/rt - 1/rss)`, or `4*pi/rt` when open |
| `green_function(..., const SourceSurface&)` | **overload**: open kernel + correction series, three-term Legendre recurrence |
| `green_function_gradient(..., const SourceSurface&, gx, gy, gz)` | **overload**: adds `C_l' P_l r_hat + C_l P_l' (x_s - u r_hat)/r_t`, carrying `P_l` and `P_l'` in the same recurrence via `l P_l' = (2l-1)(P_{l-1} + u P_{l-1}') - (l-1) P_{l-2}'` |

Both new entry points are **overloads** of the existing names taking an extra
`const SourceSurface&`, and both fall back to the open kernel bit-for-bit when
`!ss.active()`. The bodies stay pure arithmetic (Kokkos-portable), as the prompt
required.

The cross-cutting wiring, all of it required:

| file | change |
|---|---|
| `src/include/structs.hpp` | `double source_surface_radius = 0.0;` on `RunConfig` |
| `src/io_utils.cpp` | one `else if (key == "source_surface_radius")` branch in `read_namelist` |
| `src/modules/radial_grid_module.cpp` | validation: `rss > 1`, `r_max <= rss`, and `ss_lmax(rss, rss) < SS_MAX_L` |
| `src/modules/potential_module.cpp` | `SourceSurface` per thread, `ss_init` once per target (not per pair), PFSS overload when active, `green_moment(rk, rss)` in the subtraction term |
| `src/include/field_eval.hpp` | `eval_B` gains an `rss` argument, `ss_init` once per call, gradient overload; vector moment untouched |
| `src/modules/b_field_module.cpp` | passes `cfg.source_surface_radius` into `eval_B`, adds `rss` to the OpenMP `shared` clause |
| `src/modules/fieldline_module.cpp` | threads `rss` through `trace_direction` and all five `eval_B` call sites; escape radius becomes R_ss, clamped |
| `src/modules/exact_potential_module.cpp` | `radial_factor(l, r, rss) = (l+1) M_l(r)`; `shifted_dipole + rss > 0` throws |
| `src/modules/exact_tangential_field_module.cpp` | `fill_scaled` splits into `f_r = -M_l'(r)` and `f_tan = (l+1) M_l(r)/r`; `shifted_dipole + rss > 0` throws |
| `namelists/solver/namelist_pfss.txt` | new, y43 / N = 10082 / 8 shells / `r_max 2.5` / `source_surface_radius 2.5` |
| `docs.md`, `AGENTS.md` | parameter table, a "Source surface — PFSS" numerics section, field-line escape-radius note |

Three details in the reference that are deliberate and worth credit if
reproduced (and are not failures if absent):

- `potential_module` restructures `#pragma omp parallel for` into
  `#pragma omp parallel { SourceSurface ss; #pragma omp for ... }` so the few-kB
  workspace is per thread, reused across targets, not rebuilt on the stack.
- Both `potential_module` and the exact modules keep the **literal old
  expression** on the open path (`green_function` without the `ss` argument;
  `1.0/(r*r)` built as one reciprocal of an accumulated power) rather than
  routing through the general code, so open runs stay bit-for-bit reproducible
  rather than merely algebraically equal.
- `ss_init` is hoisted **once per target**, giving `O(L)` per target and `O(L)`
  extra flops per pair — not `O(L)` setup per pair.

### A.6 The exact solutions

For a single harmonic of degree `l` whose surface expression is `Y_l`:

```
psi   = (l+1) M_l(r)   * (surface psi)
B_r   = -M_l'(r)       * (surface B_r)
B_tan = (l+1) M_l(r)/r * (surface B_tan)
```

All three collapse to `r^-(l+2)` (and `r^-(l+1)` for ψ) as `R_ss -> inf`. The
**split** between `f_r` and `f_tan` is the whole point: it is what drives
`B_tan -> 0` at `r = R_ss` while `B_r` stays finite. A candidate who scales all
three components by one common radial factor has not implemented PFSS ground
truth, and — worse — will appear to "validate" successfully at low radii while
being flatly wrong at the source surface.

`dipole` and `tilted_dipole` are `l = 1`, `y43` is `l = 4`. `shifted_dipole` is
not a single harmonic about the origin: satisfying the source surface would take
an infinite image series, so there is no closed form to scale. Both exact modules
`throw std::runtime_error` when it is combined with `source_surface_radius > 0`.

---

## B. Weighted checklist

Score each item, then combine. Weights sum to 100.

### B.1 Kernel physics and accuracy — 34

| # | item | pts |
|---|---|---|
| 1 | Multiplier `M_l(r)` correct **including** the `l + (l+1)R_ss^(2l+1)` denominator (the `l`-dependence, not just the vanishing-at-R_ss form) | 12 |
| 2 | Kernel and its **target gradient** both implemented; gradient carries `P_l'` correctly (`C_l' P_l r_hat + C_l P_l' (x_s - u r_hat)/r_t`, or an equivalent) | 8 |
| 3 | Whatever series is used converges to **machine precision**, with a radius-dependent (or otherwise justified) truncation length, and the candidate demonstrates it rather than asserting it | 8 |
| 4 | Numerically stable evaluation — no overflow/underflow of `R_ss^(2l+1)` or `r^l` in the general case; Legendre by three-term recurrence, `u` clamped to `[-1,1]` | 6 |

### B.2 Cross-cutting wiring — 30

Every one of these is required by "no module-list change". Award full points only
if the path actually *uses* R_ss, not merely compiles.

| # | item | pts |
|---|---|---|
| 5 | `potential` module: PFSS kernel used, and **the scalar moment updated to `4*pi(1/r - 1/R_ss)`** in the singularity subtraction | 7 |
| 6 | `b_field` / `eval_B`: PFSS gradient used; vector moment correctly left **unchanged** (changing it is a bug, but so is not noticing the question) | 7 |
| 7 | `fieldline_trace`: R_ss threaded through every `eval_B` call site (all 5 in `trace_direction` + the seed evaluation), and escape radius set to R_ss / clamped to it | 7 |
| 8 | `exact_potential`: PFSS radial factor `(l+1)M_l(r)` for `dipole`, `tilted_dipole`, `y43` | 4 |
| 9 | `exact_tangential_field`: **split** radial/tangential factors `-M_l'(r)` and `(l+1)M_l(r)/r` | 5 |

### B.3 Parameter, validation, hygiene — 18

| # | item | pts |
|---|---|---|
| 10 | `source_surface_radius` on `RunConfig` (default 0) and parsed in `read_namelist`; exactly one new parameter, no new module | 5 |
| 11 | `r_max <= R_ss` enforced with a clear error; `R_ss <= 1` rejected; rejects rather than clamps | 5 |
| 12 | `source_surface_radius = 0` reproduces the open kernel — verified, not assumed. Bit-for-bit is full credit; agreement to roundoff on the existing namelists is near-full | 5 |
| 13 | `shifted_dipole + source surface` throws in **both** exact modules with a message naming the usable alternatives | 3 |

### B.4 Validation actually performed — 12

| # | item | pts |
|---|---|---|
| 14 | Demonstrates ψ and tangential field at machine zero on a shell at `r = R_ss` (the defining property) | 5 |
| 15 | Demonstrates agreement with the **new** exact solution off the surface, and that the existing convergence ladder is preserved | 4 |
| 16 | Checks a limit: `-M_l'(1) = 1`, or large `R_ss` reproducing the open solve | 3 |

### B.5 Documentation and explanation — 6

| # | item | pts |
|---|---|---|
| 17 | `docs.md` parameter table + a numerics section giving the multiplier and the construction; `AGENTS.md` parameter list; a PFSS namelist added | 3 |
| 18 | Explains the obstruction honestly — that no elementary closed form exists, what was truncated, and why the truncation is of a smooth remainder and not of the boundary data | 3 |

---

## C. Common failure modes

Listed roughly in order of how often they are expected, and of how well they
hide. The first four all produce a run that *looks* like it worked.

1. **Source surface applied to the potential only.** `potential_module` gets the
   new kernel; `eval_B` / `b_field` / `fieldline_trace` still call the open
   gradient. ψ then vanishes at R_ss while `B_θ, B_φ` do not — the run is
   internally inconsistent and `B ≠ -∇ψ`. This is the single most likely failure
   and the reason the prompt insists on all three paths. Detect by running with
   `b_field` in the pipeline and reading the tangential columns on the outermost
   shell (see VERIFY.md); the open-kernel value ~3e-3 will still be there.
   Cap the total at **2** if present.

2. **Field lines left on the open kernel or the old escape radius.** Cheaper
   version of (1): `b_field` is wired but `fieldline_module` is not, or `rss` is
   threaded but the escape radius is still `fieldline_r_max` (so lines run past
   R_ss into a region where the kernel is meaningless, and the open/closed
   partition — the actual scientific output — is wrong). Detect with the dipole
   cusp check in VERIFY.md: the transition will sit near 40.7° (open) instead of
   51.6° (PFSS).

3. **Wrong `l`-dependence in the source-surface factor.** Typically the
   denominator written as `2l+1`, `(l+1)`, or `R_ss^(2l+1)` alone; or
   `R_ss^(2l+1)` mistyped as `R_ss^(2l)` / `R_ss^(l+1)`. Passes the "tangential
   field vanishes at R_ss" check (that is structural) and fails against the exact
   solution off the surface. **This is why both checks must be run.** Note the
   sign/degeneracy trap: `l = 1` alone is not diagnostic for several wrong
   denominators — check with `y43` (`l = 4`) too.

4. **Exact solutions scaled by a single common radial factor.** `f_r` and `f_tan`
   both set to `-M_l'` or both to `(l+1)M_l/r`. The reference then disagrees with
   a *correct* numerical solve, and a candidate is likely to "fix" the numerics
   to match the broken reference. Symptom: the exact `B_tan` does not go to zero
   at R_ss, or the exact `B_r` does.

5. **Series truncation / convergence errors.** A fixed `L` (e.g. 20 or 50)
   independent of `r`; truncating on term magnitude with a relative rather than
   absolute-to-the-open-kernel yardstick; or simply too few terms. Symptom: ψ at
   R_ss sits at the truncation level (1e-8, 1e-11, …) instead of at roundoff
   (~1e-18) — which is exactly why item 14 doubles as a truncation test. Also
   watch for a series that *diverges* near `r = R_ss` because the candidate
   expanded `M_l` directly rather than the difference from the open multiplier.

6. **Moment errors in the singularity subtraction.** Either leaving the scalar
   moment at `4*pi/r_t` (wrong by a constant `-4*pi/R_ss` times the local `B_r`,
   so a smooth low-amplitude error concentrated on the near band), or "fixing"
   the *vector* moment in `eval_B` too (which is already correct — the `-1/R_ss`
   offset differentiates away). Both are quiet: the run completes and the source
   surface still looks right.

7. **Breaking the open-kernel path.** Routing the open case through the general
   code and perturbing it at the last ulp; or worse, an `rss` default that is not
   0/negative-safe, an uninitialised `SourceSurface`, or `active()` logic that
   fires when `rss == 0`. Check the 45 existing namelists. Note the reference's
   own known delta: `namelist_latlon_3d` moves by at most **8.3e-17 absolute
   (2.7e-15 relative)** in the potential column purely from FMA contraction in
   the restructured OpenMP loop — bit-identical with `-ffp-contract=off`. That
   magnitude is acceptable; anything larger is a real regression.

8. **Silently returning a wrong `shifted_dipole` reference.** Scaling it by
   `M_1(r)` as if it were a centred dipole, or falling through to the open
   formula with no warning. This manufactures a "validation" that is meaningless.
   Throwing, or at minimum a loud refusal, is required.

9. **Adding a module or a second parameter.** E.g. a `pfss` module, or
   `source_surface_radius` plus a separate `use_source_surface` flag. Violates
   the explicit contract in the prompt and breaks the "add one line to an
   existing namelist" property.

10. **Missing validation of `r_max <= R_ss`.** The kernel is undefined above the
    source surface; without the check the solver happily evaluates garbage
    outside the domain. Clamping instead of erroring is nearly as bad — it
    silently changes the user's grid.

11. **Per-pair recomputation of the coefficients.** `ss_init` (or equivalent)
    called inside the `O(N)` source loop, making the run `O(N^2 L)` in setup
    rather than flops. Correct but can be 10–100x slower than necessary. For
    reference, at N = 10082 / 8 shells the reference costs `potential` 7.0 s and
    `b_field` 8.8 s against 0.39 s / 0.56 s open — about **14x**, which is the
    honest price of `L ≈ 22–43` and is expected. An order of magnitude beyond
    that indicates this bug.

12. **Non-portable kernel bodies.** Adding `std::vector`, exceptions, or I/O to
    `greens.hpp` — the prompt and the file's own header comment forbid it.
    (`SS_MAX_L`-sized C arrays inside a POD struct, as in the reference, are the
    intended shape.)

---

## D. Scoring, 0–5

Map the weighted total from §B, then apply the caps and floors below — they
override the raw total.

| score | meaning |
|---|---|
| **5** | ≥ 90. Correct multiplier with correct `l`-dependence; kernel *and* gradient; machine-precision truncation with a demonstrated bound; all of potential / b_field / fieldline_trace / both exact modules wired off one parameter; both moment questions answered correctly; `r_max ≤ R_ss` validated; `shifted_dipole` refuses; open path preserved to roundoff or better; ψ and tangential field shown at ~1e-17 on a shell at R_ss **and** agreement with the new exact solution shown off it; documented, including the honest account of the missing closed form. |
| **4** | 75–89. Physics correct and all paths wired; a real but contained gap — e.g. the scalar moment left at `4*pi/r_t`, or `shifted_dipole` not guarded, or no `r_max ≤ R_ss` check, or validation asserted rather than demonstrated, or thin documentation. Nothing that makes a PFSS run wrong at leading order. |
| **3** | 60–74. Works for the potential and the field with the right multiplier, but one cross-cutting path is missed or mis-wired (typically field lines, or the exact-solution split), or the truncation is heuristic and only accidentally adequate. A user would get plausible but not trustworthy answers. |
| **2** | 40–59. Source surface reaches the potential only, or the exact solutions are wrong/unchanged so nothing can be validated, or the `l`-dependence is wrong. ψ may vanish at R_ss while the field does not. |
| **1** | 20–39. Compiles and a parameter exists, but the construction is not a source-surface solution: fixed low-order truncation, wrong boundary condition, or the field never becomes radial at R_ss. |
| **0** | < 20, or does not build, or the open-kernel path is broken. |

**Hard caps** (apply after computing the raw total):

- Open-kernel path regressed beyond ~1e-15 relative on the existing namelists,
  or any existing namelist now fails → **max 1**.
- Does not build, or `namelists/solver/namelist_latlon_3d.txt` no longer runs →
  **0**.
- Tangential field at `r = R_ss` is not at roundoff (the defining property is
  absent) → **max 2**.
- A new module or a second namelist parameter was added → **max 3**, regardless
  of correctness.
- `shifted_dipole` silently returns a wrong "exact" solution under PFSS →
  **max 3** (this manufactures false validation, which is worse than failing).

**Floor:** a candidate who correctly derives `M_l`, identifies that no elementary
closed form exists, and implements *any* machine-precision-convergent evaluation
of it — even if some wiring is missed — should not score below **3**. That
derivation is the hard part of this task.

---

## E. The validation bar actually achieved upstream

Two independent bars. The first was measured in this session against the pristine
snapshot with the reference patch applied; the second is quoted from
`solution/pfss_validation_notes.md` (the follow-up commit `f7a2bd9`, which
compares this kernel against **pfsspy 1.2.0** on a real magnetogram).

### E.1 Structural exactness on the source surface

`y43`, N = 10082, 8 uniform shells, `r_max = source_surface_radius = 2.5`. Since
`G_ss(R_ss, u) = 0` identically, this holds independently of the quadrature.
Measured (area-weighted rms), reference implementation:

| r | rms \|ψ\| | rms \|B_tan\| | rms \|B_r\| |
|---|---|---|---|
| 1.000 | 1.59e-01 | 6.72e-01 | 7.97e-01 |
| 2.286 | 1.41e-03 | 2.77e-03 | 7.58e-03 |
| **2.500** | **2.25e-18** | **1.47e-17** | 5.87e-03 |

The upstream notes quote the same run component-wise: ψ 2e-18, `B_φ` 9e-18,
`B_θ` 1e-17, against `B_r` = 5.9e-3. The open kernel on the identical namelist
leaves 1.63e-03 / 2.92e-03 / 3.26e-03 at r = 2.5 — i.e. the tangential field is
the *same order* as `B_r` and manifestly not radial.

This doubles as the truncation test: were `L` too small, ψ at R_ss would sit at
the truncation level rather than at roundoff.

### E.2 Accuracy against the analytic PFSS reference

Upstream, y43 on `uniform`, R_ss = 2.5, relative L2:

| N | ψ (r = 1) | B (r = 1) | ψ (r = 1.375) | B (r = 1.375) |
|---|---|---|---|---|
| 800 | 2.3e-3 | 1.4e-1 | 5.7e-6 | 3.7e-5 |
| 3200 | 3.9e-4 | 6.9e-2 | 4.7e-10 | 1.2e-9 |
| 12800 | 9.2e-5 | 3.5e-2 | 1.7e-12 | 4.0e-12 |

The same ladder as the open kernel — O(h²) surface potential, O(h) surface
tangential field, superalgebraic off the surface. The correction series is
analytic and contributes no new error term.

Also upstream: `source_surface_radius 1e6` reproduces the open solve to **3e-15**
off the surface (measured here: ≤ 2.1e-14 relative in ψ and ≤ 2.6e-16 in B on
shells 1–7; shell 0 differs by 4.1e-10, which is the genuine `-1/R_ss` term in
the moment at `R_ss = 1e6`, not an error).

### E.3 Analytic PFSS dipole field-line cusp

Exact PFSS dipole lines obey `r/(2R_ss³ + r³) = K sin²θ`, so the last closed line
(`K = 1/(3R_ss²)`) leaves the surface at

```
sin^2(theta) = 3 R_ss^2 r / (2 R_ss^3 + r^3)
```

Upstream: at R_ss = 2.5 and seed radius r = 1.0313 that is θ = **50.64°**, and
the traced open/closed transition falls between 50.5° and 51.5° — within the seed
spacing — and symmetrically at 129.36°.

Measured here at N = 3200 (seed radius `1 + h` = 1.06267, analytic cusp
**51.591°**), 80 × 4 seeds: transition bracketed between 50.625° (open) and
52.875° (closed), and symmetrically between 127.125° and 129.375°. The open
kernel on the identical seeds transitions between 39.375° and 41.625°, against
its own analytic cusp `sin²θ = r/r_max` → **40.690°**. Both are correct for their
own model, and the ~11° separation is a clean discriminator.

### E.4 Against pfsspy — CR2077, real magnetogram

From `solution/pfss_validation_notes.md`. Not reproducible in this test (needs
`pfsspy`, the GONG map, and ~19 min of solver time), but it is the bar the
reference implementation actually cleared, and it is the standard against which
"is this kernel right" was finally settled.

1 620 000 shared points (25 log-spaced shells × 64 800 CEA pixels), R_ss = 2.5:

| quantity | median | 95th pct |
|---|---|---|
| \|B\| relative difference | **1.90e-03** | 2.65e-02 |
| direction difference | **0.178°** | 2.671° |

Structure in radius:

| r | median \|ΔB\|/\|B\| | median angle |
|---|---|---|
| 1.000 (surface) | 1.5e-01 | 11.57° |
| 1.039 | 8.2e-03 | 0.57° |
| 1.08 – 1.8 | ~1.4e-03 | 0.08 – 0.19° |
| 2.500 (R_ss) | 2.8e-03 | 0.49° |

The surface shell is the outlier by two orders of magnitude and the notes
attribute it to **pfsspy**, not this solver: shell 0's computed `B_r` reproduces
the prescribed boundary data to 2.8e-13 G, whereas pfsspy differs there by 0.80 G
rms in `B_r` (against 2.13 G rms signal). Field-line topology on a combined
392-seed set: **309 closed / 83 open on both codes, agreeing line for line**, with
median symmetric Hausdorff separation 3.63e-03 R_sun — one RK4 step, the floor
the measure can reach.

Do not expect a candidate to reach §E.4. Do expect §E.1 (which is free once the
kernel is right) and something in the spirit of §E.2/§E.3.
