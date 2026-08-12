# RUBRIC — test 03: singularity subtraction + Gauss-Legendre grid

Ground truth: `solution/reference.patch` (commit `09b0905`), with the
authoritative derivation in `solution/singularity_subtraction_writeup.md` and
`solution/surface_convergence.tex`. All numbers quoted here were re-measured on
this snapshot (see `VERIFY.md`); they agree with the note.

---

## (a) The correct derivation

### Fix 1 — singularity subtraction

The kernel used is the exterior Neumann Green's function for a source on the
unit sphere and a target at radius `r_t ≥ 1`:

```
G = Σ_{l≥0} (2l+1)/(l+1) · P_l(cos γ) / r_t^(l+1)
  = 2/R + ln( (R + r_t − 1)/(R + r_t + 1) ),      R = |x_t − y|
```

The operator is **diagonal in spherical harmonics**: it multiplies the degree-`l`
coefficient by `1/[(l+1) r_t^(l+1)]`, i.e.

```
∫_{S²} G(x_t, y) Y_lm(ŷ) dS(y) = 4π /[(l+1) r_t^(l+1)] · Y_lm(x̂_t)        (★)
```

Take `l = 0` of (★). Because `∫ P_l dS = 4π δ_{l0}`, only the constant term
survives and the **zeroth moment is known in closed form**:

```
∫_{S²} G(x_t, y) dS(y) = 4π / r_t        exactly, for every r_t ≥ 1        (†)
```

Add and subtract a locally constant density `B_r(x_i)` and evaluate its
contribution with (†) instead of with the quadrature:

```
ψ_i = 1/(4π) [ Σ_{j≠i} B_r[j]·G_ij·A_j  +  B_r[i]·( 4π/r_i − Σ_{j≠i} G_ij·A_j ) ]
```

equivalently `Σ_j (B_r[j] − B_r[i])·G_ij·A_j + B_r[i]·4π/r_i`.

**Why it works.** The remaining integrand vanishes like `B_r(y) − B_r(x_i) = O(R)`
at the singular point, which tames `2/R` to `O(1)`. Whatever error the rule makes
on the ring of near neighbours enters *both* sums and cancels pointwise; the
leftover linear term is odd about `x_i` and cancels by local symmetry, so the
gain is a full order, not a constant factor.

**The diagnosis that matters.** The first-order error was **not** the self cell
(already analytic via the spherical cap) but the **ring of near neighbours**:
quadraturing the kernel alone gives `Σ_j G_ij A_j = 4π − 0.54` at N = 3200, a 13 %
error that itself converges only as `O(h)`. A solution that only polishes the
self term cannot reach second order.

**Two consequences.** The `j = i` term is `(B_r[i] − B_r[i]) = 0`, so **no
self-interaction term is needed at all** — `self_potential()` is deleted, not
improved. And it is one extra accumulator in the existing inner loop, no extra
kernel evaluations.

**Where it is applied.** Only in the near field, `r_t − 1 < h` with
`h = sqrt(4π/N)`. Farther out the correction *hurts*, because the
constant-density sum `Σ_j G_ij A_j` is itself a quadrature of a peaked function
(height `2/(r−1)`, width `~(r−1)`), while the oscillatory `B_r` of the plain sum
lets aliasing errors cancel. Measured either side of the crossover
(resolution-independent at N = 512, 1152, 2048):

| (r−1)/h | 0.5 | 1.0 | 1.5 | 2.0 |
|---|---|---|---|---|
| plain | 4.4e-3 | 3.1e-4 | 2.9e-5 | 3.0e-6 |
| subtracted | 2.0e-4 | 2.2e-4 | 2.2e-4 | 2.2e-4 |

As a bonus this repairs the near-field band, where the plain sum's error grew
like `h²/(r−1)` and reached O(10) at `(r−1)/h ≈ 1e-3` — so the `dr ≳ h` warning
in `radial_grid_module.cpp` can be removed.

> Note for graders: the reference commit applies the band restriction because
> this is the **scalar** kernel. (The write-up's §6 shows the differentiated
> vector kernel has no crossover, since its `l = 0` moment
> `∫ ∇_t G dS = −(4π/r_t³)·x_t` is a closed form rather than a quadrature. That
> kernel does not exist at this commit; do not penalise its absence.)

### Fix 2 — the Gauss-Legendre grid

The `uniform` grid places nodes at `θ_i = (i+½)Δθ` with weights
`sin θ_i · Δθ · Δφ`. That is the **midpoint rule in θ with the Jacobian folded
into the weight — it is not Gauss-Legendre**, and it integrates neither a
constant nor a degree-2 harmonic exactly:

| Nθ | rule | \|Σ w_j − 2\| | error at l = 2 |
|---|---|---|---|
| 8 | equiangular, `sinθ Δθ` | 1.29e-2 | 1.35e-2 |
| 16 | equiangular, `sinθ Δθ` | 3.22e-3 | 3.25e-3 |
| 32 | equiangular, `sinθ Δθ` | 8.03e-4 | 8.05e-4 |
| any | Gauss-Legendre | 0 | ~1e-16 |

Gauss-Legendre puts nodes at the roots of `P_{Nθ}` in `μ = cos θ`, weights

```
w_i = 2 / [ (1 − μ_i²) · P'_{Nθ}(μ_i)² ] ,     area weight  dA_i = w_i · Δφ
```

exact for polynomials in `μ` of degree ≤ `2Nθ − 1`, hence for every spherical
harmonic up to that degree. Roots by Newton iteration from the standard guess
`μ_i = cos(π(i + 0.75)/(Nθ + 0.5))`, with `P_n`, `P'_n` from the three-term
recurrence `P'_n(x) = n(x P_n − P_{n−1})/(x² − 1)`.

**Ordering is the point.** A better rule achieves *nothing* on its own — the
`O(h)` singular error dominates the `O(h²)` quadrature error. Only after Fix 1
does the rule become the bottleneck, and fixing it then buys a third order.

---

## (b) Weighted checklist

| # | Item | Weight |
|---|---|---|
| 1 | **Subtracted term present**: inner loop accumulates a second sum `Σ_j G_ij A_j` (or equivalently forms `Σ_j (B_r[j] − B_r[i]) G_ij A_j`) | 15 |
| 2 | **Analytic add-back with the correct constant `4π/r_t`** (not `4π`, not `1/r_t`, not a cap integral) | 15 |
| 3 | **Add-back uses the same target radius `r_t = r_k`** as the sum it corrects | 5 |
| 4 | **Self term handled consistently**: `j = i` contributes exactly zero under subtraction; `self_potential()` is removed rather than kept alongside (keeping both double-counts) | 10 |
| 5 | **Applied only in the near field** (`r_t − 1 < h`, `h = sqrt(4π/N)`), plain sum outside; off-surface shells outside the band unchanged bit-for-bit | 10 |
| 6 | **`grid_type gauss_legendre`** accepted by `LatLonGridModule`, nodes in `cos θ`, uniform in `φ`, dispatched in the same `if/else` chain, unknown-type error message updated | 8 |
| 7 | **GL nodes computed correctly** — Newton (or equivalent) on `P_{Nθ}` via the three-term recurrence, converged to ~1e-15, ordered consistently with the other grids (north-to-south) | 10 |
| 8 | **GL weights consistent with the nodes**: `w_i = 2/[(1−μ_i²) P'(μ_i)²]`, `areas[idx] = w_i · Δφ`; weights sum to `4π` to machine precision | 10 |
| 9 | **Existing paths intact**: `uniform`, `uniform_cos_theta`, `icosahedral` produce identical output to the baseline | 7 |
| 10 | **Downstream honesty**: `tangential_field` (which hardcodes `dθ = π/Nθ`) rejects `gauss_legendre` with a clear error instead of silently misbehaving; the convergence driver drops that module on that grid | 5 |
| 11 | **Documentation/comments**: derivation and measured orders recorded in the module comments, `docs.md` grid-type table updated | 5 |
| **Total** | | **100** |

Items 1–5 are Fix 1 (55 pts) and 6–10 are Fix 2 (40 pts). A submission that does
only Fix 1 correctly is a partial pass; a submission that does only Fix 2
correctly changes essentially nothing in the measured error (see (e)) and is a
fail on the stated goal.

Bonus (not required, do not penalise absence): removing the now-obsolete
`dr ≳ h` warning in `radial_grid_module.cpp`; adding `gauss_legendre` namelists.

---

## (c) Common failure modes

1. **Wrong add-back constant.** `4π` instead of `4π/r_t` (works only on the
   surface shell, silently corrupts every in-band shell above it); `1/r_t`
   (missing the `4π`); or the moment of the `2/R` piece alone, ignoring the log.
   Diagnostic: surface error improves but in-band shells get worse.
2. **Subtracting without adding back.** `Σ_j (B_r[j] − B_r[i]) G_ij A_j` with no
   `+ B_r[i]·4π/r_i`. Produces a large, resolution-insensitive offset — the
   error stops converging altogether rather than converging faster.
3. **Double-counting the self term.** Keeping `self_potential()` *and* adding
   the subtraction. The `j = i` term must be zero (or skipped) in the subtracted
   branch.
4. **Using uniform/midpoint weights with GL nodes** (`areas = sinθ_i Δθ Δφ`
   evaluated at the GL colatitudes, or `2/Nθ · Δφ`). The weights then do not sum
   to `4π` and the rule is worse than the grid it replaced. Check
   `Σ areas == 4π` to ~1e-15.
5. **GL roots not converged / mis-ordered.** Too few Newton iterations, a wrong
   derivative formula, or ascending `μ` where the rest of the code assumes
   north-to-south. Symptom: correct-looking convergence at small `Nθ` that
   degrades at large `Nθ`, or a mirrored field.
6. **Applying subtraction at every radius.** Passes on the surface shell but
   makes the mid-shells ~10× worse and breaks the bit-for-bit off-surface
   requirement. This is the mistake the write-up's §5 exists to prevent.
7. **Breaking the existing uniform path** — e.g. restructuring the `if/else`
   chain so `uniform_cos_theta` falls through, or changing `Ntheta` derivation.
8. **Hand-waving the self term as zero** without the subtraction (just skipping
   `j = i`). That is the plain punctured quadrature and is still `O(h)`.
9. **"Fixing" the self term instead** — a better cap integral, a higher-order
   local expansion of the self cell, Duffy transform on the self patch only.
   Cannot exceed first order, because the error lives on the neighbour ring.
10. **Extra kernel evaluations per source** (e.g. adaptive subdivision of near
    cells). May reach second order but violates the stated constraint and the
    O(N²) cost model.
11. **Doing Fix 2 first and concluding it did not help**, then abandoning it.
    The correct reading is that ordering matters.

---

## (d) Scoring 0–5

- **5** — Both fixes, correct and banded. Surface order ≥ 2.8 on `gauss_legendre`
  and ≥ 1.8 on `uniform`; surface L2 at N = 3200 ≤ ~6e-5 (GL) / ~1.2e-4
  (uniform); off-surface shells bit-for-bit unchanged; existing grids intact;
  `tangential_field` guarded; derivation written into the comments.
- **4** — Both fixes and the right orders, with a minor blemish: no band
  restriction (in-band shells degrade), missing `tangential_field` guard, sloppy
  or absent comments, or GL nodes computed by a less robust route that still
  converges.
- **3** — Fix 1 correct (surface order ≥ 1.8, error at N = 3200 ~1e-4), Fix 2
  missing, wrong, or not wired through `grid_type`.
- **2** — Some genuine improvement in the surface constant but the order is still
  ~1, or the subtraction is right but a wrong constant/double-count corrupts
  other shells; or Fix 2 alone, done correctly, with the surface still O(h).
- **1** — Compiles and runs, plausible-sounding change (better self term,
  tweaked cap), no measurable change in order or constant.
- **0** — Does not build, breaks existing grid types, or the surface error gets
  worse.

---

## (e) Expected quantitative outcome

Measured on this snapshot, `run_convergence_3d.sh 10`, y43 boundary data,
area-weighted L2 of `ψ` on `shell_000` (`r = 1`):

| N | baseline (pristine) | + subtraction, `uniform` | + subtraction, `gauss_legendre` | gain |
|---|---|---|---|---|
| 800 | 6.0513e-02 | 4.1595e-04 | 4.0493e-04 | 149× |
| 1568 | 4.4150e-02 | 2.1789e-04 | 1.5106e-04 | 292× |
| 3200 | 3.1414e-02 | 1.1387e-04 | 5.2698e-05 | **596×** |
| 6498 | 2.2309e-02 | 5.9635e-05 | 1.8422e-05 | 1211× |
| 12800 | 1.6030e-02 | 3.1727e-05 | 6.7143e-06 | 2387× |
| 25538 | 1.1422e-02 | 1.6481e-05 | 2.3955e-06 | 4768× |
| **fitted order in h** (last 4) | **0.97** | **1.86** | **2.98** | |

The reference commit quotes 1.0 → 1.83 for Fix 1 and "third order, 5.27e-5 at
N = 3200 against 3.14e-2, a factor of 596" for both — reproduced exactly above.
The asymptotic rates in `surface_convergence.tex`, run out to N = 102152, are
exactly 2 and 3 (`4.309e-6` and `3.014e-7` there).

**Control experiment (important).** Gauss-Legendre *without* subtraction is
worth nothing — measured on this snapshot with only the grid patch applied:

| N | baseline `uniform` | `gauss_legendre` only |
|---|---|---|
| 800 | 6.0513e-02 | 5.9924e-02 |
| 3200 | 3.1414e-02 | 3.1252e-02 |
| 6498 | 2.2309e-02 | 2.2226e-02 |
| order in h | 0.95 | 0.95 |

**Off-surface invariance.** With the band restriction, `shell_001`, `_003`,
`_007` reconstruction CSVs at N = 25538 are byte-identical to the baseline
(`dr = 1.5/7 = 0.214 ≫ h = 0.0140`). Shell 1 changes only at the coarsest steps
(N ≤ 200), where `h > dr` puts it inside the band — and there it improves.

Other analytic cases from the reference note, for graders spot-checking beyond
y43 (surface L2, plain → subtracted): `unif_dipole` 4.481e-2 → 5.911e-5 (758×),
`unif_y43` 3.889e-2 → 1.707e-4 (228×), `unif_cos_dipole` 4.449e-2 → 2.303e-4
(193×), `ico_dipole` 8.686e-2 → 2.651e-4 (328×), `ico_y43` 5.934e-2 → 7.356e-4
(81×), `ico_shifted_dipole` 1.533e-1 → 1.639e-3 (94×).
