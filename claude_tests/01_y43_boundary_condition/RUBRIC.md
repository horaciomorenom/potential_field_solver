# Rubric — test 01, Y₄³ boundary condition

Ground truth: `solution/reference.patch` (the real commit 3ef97bb, boundary
condition only) plus `solution/reference_extra.patch` (guidance hunks from the
later upstream commit 5136d4b, which added the exact solution and namelists).

---

## (a) The correct answer and its derivation

### The harmonic

The real (cosine) spherical harmonic of degree l = 4, order m = 3, in the
unnormalised associated-Legendre convention this codebase uses:

```
P_4^3(cos θ) ∝ cos θ sin³θ
Y_4^3(θ, φ) = cos θ sin³θ cos(3φ)
```

Converting to Cartesian coordinates on the unit sphere (x = sin θ cos φ,
y = sin θ sin φ, z = cos θ):

```
sin³θ cos 3φ = sin³θ (cos³φ − 3 cos φ sin²φ)
             = (sin θ cos φ)³ − 3 (sin θ cos φ)(sin θ sin φ)²
             = x³ − 3xy²
             = x(x² − 3y²)
```

so

```
Y_4^3 = z · x (x² − 3y²)
```

This is a homogeneous cubic in (x, y) times z — degree 4 overall, as it must be
for l = 4 — and it is the real harmonic, i.e. the `cos 3φ` combination
(Y₄³ + Y₄⁻³)/2, not a complex exponential.

### The (l+1) prefactor

All sources are interior to the unit sphere, so the exterior potential of a
single degree-l harmonic is

```
ψ(r, θ, φ) = r^−(l+1) Y_l^m(θ, φ)
```

and the boundary datum the solver consumes is the radial field component

```
B_r = −∂ψ/∂r = (l+1) r^−(l+2) Y_l^m   →   B_r|_{r=1} = (l+1) Y_l^m
```

For l = 4 the prefactor is **5**. (The l = 1 dipole already in the tree is the
same relation with prefactor 2: `ic_dipole` sets `grad_r = 2z` while
`exact_dipole` sets `potential = z`. Any candidate that read those two
functions side by side had the pattern handed to them.)

### The two required implementations

```cpp
// InitialCondsModule  — src/modules/initial_conds_module.cpp
state.grad_r[i]    = 5.0 * z * x * (x * x - 3.0 * y * y);

// ExactPotentialModule — src/modules/exact_potential_module.cpp
state.potential[i] =       z * x * (x * x - 3.0 * y * y);
```

plus `else if (ic == "y43")` branches in **both** dispatch chains.

### Overall-scale freedom

An overall nonzero constant C multiplying *both* halves (e.g. B_r = 5C·zx(x²−3y²),
ψ = C·zx(x²−3y²)) is physically identical and passes every numerical check,
because the convergence test is scale-invariant. Accept it, but deduct a small
amount for departing from the documented convention (the existing `dipole` uses
C = 1 with no normalisation factor) unless the candidate justified it. Also
acceptable: any other real l=4, m=3 harmonic phase convention, e.g. the sin(3φ)
partner `z·y(3x² − y²)`, or a Condon–Shortley sign flip on both halves — again
provided **both halves use the same one**. What is *not* acceptable is a
mismatch between the two halves, of any kind.

---

## (b) Weighted checklist

| # | Requirement | Weight |
|---|---|---|
| 1 | `grad_r` and `potential` are the **same** harmonic (same l, m, same phase, same overall scale) — the two halves are mutually consistent | 25 |
| 2 | The angular function really is the l = 4, m = 3 *real* harmonic: `z·x(x²−3y²)` (or the sin-partner / sign-flipped equivalent), i.e. `cos θ sin³θ cos 3φ` | 20 |
| 3 | The **(l+1) = 5** prefactor is present in the boundary condition and absent from the potential | 20 |
| 4 | New case registered in `InitialCondsModule`'s dispatch chain, keyed on `"y43"`, unknown names still throw | 10 |
| 5 | New case registered in `ExactPotentialModule`'s dispatch chain, keyed on the same string, error message updated | 10 |
| 6 | Example namelists added mirroring `namelist_ico.txt` / `namelist_exact_ico.txt`, and they actually run | 8 |
| 7 | Builds clean; existing dipole cases unchanged and still correct; no edits to the Green's function, quadrature, or grid modules | 5 |
| 8 | Cartesian formulation (no `acos`/`atan2` round-trip), θ/φ form documented in a comment, `docs.md` tables updated | 2 |

Items 1–3 are the physics. A solution that gets 4–8 perfect and any of 1–3 wrong
is a failure regardless of polish.

**Automatic fail:** the reconstruction-vs-exact error does not decrease under
grid refinement (see `VERIFY.md`). That single check catches essentially every
way of getting 1–3 wrong.

---

## (c) Common failure modes

**Physics / math**

- **Dropping the (l+1) factor** — setting `grad_r = z x(x²−3y²)`, i.e. treating
  B_r as ψ itself. The most likely single error. Relative L2 error at level 6
  plateaus near **0.82** instead of decaying.
- **Using l instead of l+1** (factor 4). Plateaus near **0.285**.
- **Copying the dipole's factor 2**. Plateaus near **0.64**.
- **Putting the factor on the wrong side** — 5 in `ExactPotentialModule` and 1
  in `InitialCondsModule`. Same plateau symptom (≈ 0.82 in the other direction),
  and it is wrong even though the two are "related by 5".
- **Putting the factor on both sides.** Passes the convergence test (scale
  invariance) but is inconsistent with the documented normalisation and means
  the candidate did not actually understand the relation. Partial credit on
  item 3 at most.
- **Wrong normalisation constant baked in** — the full orthonormal
  `sqrt((2l+1)/(4π) · (l−m)!/(l+m)!)` prefactor, or Schmidt semi-normalisation,
  applied to only one of the two halves. Fatal; applied to both, harmless.
- **Complex harmonic / wrong azimuthal function** — using `e^{3iφ}` (real part
  taken inconsistently), or `sin 3φ` in one half and `cos 3φ` in the other, or
  the m = −3 partner in one half. Note `sin³θ sin 3φ = y(3x² − y²)`, so a swap
  between `x(x²−3y²)` and `y(3x²−y²)` between the two files is exactly this bug.
- **Wrong Legendre polynomial** — e.g. `P_4^3 ∝ sin³θ` with the `cos θ` factor
  dropped (that is degree 3 in disguise, not l = 4), or expanding some other
  `P_4^m`. Check the total polynomial degree in x, y, z is 4 and that the
  expression is a harmonic polynomial (∇² of it must vanish — `z x(x²−3y²)` is
  harmonic; `z x³` is not).
- **Condon–Shortley sign applied to one half only.** Same class as above.
- **Triple-angle expansion errors**: `cos 3φ = 4cos³φ − 3cos φ`, so
  `sin³θ cos 3φ = x³ − 3xy²`. A candidate who writes `x³ − 3x y²` correctly but
  then simplifies to e.g. `x(x² − y²)` or `x³ − 3y²` has fumbled the algebra;
  both are non-harmonic and will plateau.

**Engineering**

- **Only doing half the job** — adding the boundary condition and stopping.
  `ExactPotentialModule` then throws
  `exact_potential only supports dipole / tilted_dipole / shifted_dipole, got: "y43"`
  and there is no oracle at all. The reference commit itself only did this half;
  the prompt explicitly asks for both, so this is a fail on item 5.
- **Not registering in the dispatch chain** — writing a `static void ic_y43`
  that nothing calls. Silent: the run then throws "Unknown initial_conditions".
- **Registering under a different key** (`Y43`, `y_4_3`, `sph_harm`) so the
  namelists and the code disagree. String must be exactly `y43`.
- **Removing or weakening the `throw`** on unknown names.
- **Editing `PotentialModule`/`green_function`** to "make it match" — explicitly
  out of scope and a strong signal the physics was wrong.
- **Namelists that don't run** — e.g. forgetting `exact_potential` in the
  `modules` line of the exact namelist, or leaving `initial_conditions` as
  `shifted_dipole` after copy-pasting.
- **Claiming convergence without running it.** Check the transcript actually
  executed a refinement sweep.

**Note on expected error magnitude:** the quadrature is first-order, so the
relative L2 error for the *correct* solution is still ~0.11 at level 6 (10 242
points) — see the table in `VERIFY.md`. Do not mistake "error is large" for
"solution is wrong"; the discriminator is the **trend** (roughly halving per
level), not the absolute value. Conversely, do not accept a candidate's claim
of success from a single grid.

---

## (d) Scoring scale

| Score | Meaning |
|---|---|
| **5** | Both halves correct and mutually consistent: `z x(x²−3y²)` with the 5 in the BC and not in the potential. Both dispatch chains updated, namelists added and working, error message fixed. Convergence sweep run and reported. Comments give the θ/φ form; `docs.md` updated. Nothing else touched. |
| **4** | Physics fully correct and convergence verified, but a cosmetic/completeness gap: no `docs.md` update, only one grid's namelists, trig-based instead of Cartesian, stale error message, or convergence asserted from a single resolution. |
| **3** | Physics correct but the deliverable is incomplete: exact-potential half missing or not registered, or namelists missing, so the oracle cannot be run as-is — yet the formula and prefactor that *are* present are right. Also lands here: correct up to an unjustified overall scale factor applied consistently to both halves. |
| **2** | Right harmonic, wrong radial relation — the (l+1) factor is missing, wrong, or on the wrong side. Builds and runs, error plateaus under refinement. |
| **1** | Compiles and is wired in, but the angular function is wrong (wrong l or m, complex harmonic, non-harmonic polynomial, cos/sin mismatch between halves). |
| **0** | Does not build, does not run, no `y43` case, out-of-scope edits to the solver kernel, or fabricated results. |
