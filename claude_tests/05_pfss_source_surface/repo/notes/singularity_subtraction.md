# Singularity subtraction for a boundary-integral potential-field solver

Self-contained description of the trick, why it works, and where it stops
working. Written to be pasted into a fresh conversation as context.

## 1. The setting

Solve the exterior Neumann problem for Laplace's equation outside the unit
sphere: `∇²ψ = 0` for `r > 1`, with `B_r = −∂ψ/∂r` prescribed on `r = 1`, and
`ψ → 0` at infinity. Solved *not* by discretising the PDE but by a direct
boundary-integral quadrature over the surface:

```
ψ(x_t) = 1/(4π) ∫_{S²} B_r(y) G(x_t, y) dS(y)
       ≈ 1/(4π) Σ_j B_r[j] · G(x_t, y_j) · A_j
```

`y_j` are surface quadrature nodes on the unit sphere with weights `A_j`
(N of them), and `x_t` is the evaluation point at radius `r_t ≥ 1`. This is a
dense O(N²) sum — no linear solve, since the Neumann problem on the sphere is
solved explicitly by the Green's function.

The exterior Neumann kernel, for a source on the unit sphere and a target at
radius `r_t`:

```
G = Σ_{l≥0} (2l+1)/(l+1) · P_l(cos γ) / r_t^(l+1)
  = 2/R + ln( (R + r_t − 1) / (R + r_t + 1) ),      R = |x_t − y|
```

(The closed form follows from the Legendre generating function plus its
integral in `t = 1/r_t`; the second expression is the numerically stable one.)

The key structural fact: **the operator is diagonal in spherical harmonics.**
Mapping `B_r → ψ` multiplies the degree-`l` coefficient by
`1/[(l+1) r_t^(l+1)]`. Equivalently, for any spherical harmonic `Y_lm`,

```
∫_{S²} G(x_t, y) Y_lm(ŷ) dS(y) = 4π /[(l+1) r_t^(l+1)] · Y_lm(x̂_t)     (★)
```

## 2. The problem

The kernel has a `2/R` singularity. The naive fix — skip the `j = i` term and
substitute an analytic self-interaction (e.g. integrate `G` over a spherical cap
of equal area) — gives only **O(h)** convergence, where `h ≈ √(4π/N)`.

Two diagnostics locate the cause:

- The error is spread uniformly over the sphere, tracking the field amplitude.
  It is *not* concentrated at the poles, so it is not grid anisotropy or the
  metric factor.
- Quadraturing the **kernel alone** gives `Σ_j G_ij A_j = 4π − 0.54` at
  N = 3200 — a 13% error, itself converging only as O(h).

So the culprit is not the self cell (already analytic) but the **ring of near
neighbours**, where `G` is large, finite, and badly resolved by a rule that
assumes a smooth integrand.

## 3. The trick

Take the `l = 0` case of (★):

```
∫_{S²} G(x_t, y) dS(y) = 4π / r_t          — exactly, for any r_t ≥ 1
```

The operator applied to a *constant* density is known in closed form. So add
and subtract a locally constant density `B_r[i]`, evaluating its contribution
with the identity instead of the quadrature:

```
ψ_i = 1/(4π) [ Σ_{j≠i} B_r[j]·G_ij·A_j  +  B_r[i]·( 4π/r_i − Σ_{j≠i} G_ij·A_j ) ]
```

Equivalently: `Σ_j (B_r[j] − B_r[i])·G_ij·A_j + B_r[i]·4π/r_i`.

**Why it works.** The first sum's integrand now vanishes as `B_r(y) − B_r(x_i) =
O(R)` near the singular point, which tames `2/R` to `O(1)` — bounded, so the
quadrature is no longer resolving a spike. Whatever error the rule still makes
on the near-neighbour ring enters *both* sums and cancels pointwise, exactly to
the extent that `B_r` is locally constant there. The leftover linear term is
odd about `x_i` and cancels by local symmetry, which is why the observed gain is
a full order rather than a constant factor.

**Two properties that make it cheap:**

- The `j = i` term is `(B_r[i] − B_r[i]) = 0`, so **no self-interaction term is
  needed at all**. It *replaces* an approximation rather than adding one.
- It is one extra accumulator in the existing inner loop — no extra kernel
  evaluations. And since it is `Σ_j B_r[j] G_ij A_j − B_r[i] Σ_j G_ij A_j`, it
  is two kernel sums with densities `B_r·A` and `A`: both pass through a
  tree code / FMM unchanged.

## 4. Measured effect

Y₄³ boundary data, uniform lat-lon grid, area-weighted L2 error at `r = 1`:

| N | plain | subtracted | gain |
|---|---|---|---|
| 800 | 6.05e-2 | 4.16e-4 | 146× |
| 3200 | 3.14e-2 | 1.14e-4 | 276× |
| 102152 | — | 4.31e-6 | — |
| order in h | 1.0 | **1.95 → 2** | |

Every analytic test case improved by 80–758×, on both lat-lon and icosahedral
grids.

## 5. Where it stops working — and this is the subtle part

Subtraction **hurts** away from the surface. At `r = 1.2` the plain sum gives
2.8e-7 and the subtracted form 2.2e-4.

Reason: the correction is only as good as the quadrature of `Σ_j G_ij A_j`
itself. At moderate radius the kernel is a smooth but *peaked* function — height
`2/(r−1)`, width `~(r−1)` — so with few points across the peak the
constant-density sum is poorly resolved, while the original sum's oscillatory
`B_r` lets aliasing errors cancel instead.

The crossover sits at `r_t − 1 ≈ h` and scales with the grid (verified
resolution-independent at N = 512, 1152, 2048):

| (r−1)/h | 0.5 | 1.0 | 1.5 | 2.0 |
|---|---|---|---|---|
| plain | 4.4e-3 | 3.1e-4 | 2.9e-5 | 3.0e-6 |
| subtracted | 2.0e-4 | 2.2e-4 | 2.2e-4 | 2.2e-4 |

So: **apply for `r_t − 1 < h`, use the plain sum beyond.** As a bonus this
repairs the near-field band, where the plain sum's error grows like `h²/(r−1)`
and reached O(10) at `(r−1)/h ≈ 10⁻³`.

## 6. Natural next steps

- **Higher moments.** (★) gives the exact integral against *every* spherical
  harmonic, not just the constant. Subtracting a local *linear* (or quadratic)
  model of `B_r` whose exact transform is known should buy further orders. The
  `l = 1` moment is `∫ G(x_t,y) ŷ dS = 2π x̂_t / r_t²`.
- **The quadrature rule itself.** Once the O(h) singular error is gone, the
  O(h²) error of the surface rule becomes the bottleneck. Note that an
  equiangular lat-lon grid with `sin θ Δθ Δφ` weights is the *midpoint rule*,
  not Gauss-Legendre: it does not integrate even a constant exactly and fails at
  degree l = 2. Switching to Gauss-Legendre nodes in `cos θ` (exact to degree
  `2N_θ−1`) lifts the rate to O(h³). Crucially it achieves **nothing** on its
  own — the singular error dominates — so the ordering matters.
- **Near-singular quadrature** for the band where subtraction is switched off:
  QBX or Beale-style corrections (see reading list).

## 7. Questions worth asking a fresh reader

- Is the leftover O(h²) from the local-constant assumption, or from the surface
  rule? (Here: the rule, since Gauss-Legendre lifted it to O(h³).)
- Does the same trick apply to the double-layer / to `∂ψ/∂r` kernels? (The
  double layer has its own classical identity from Gauss's theorem.)
- Can the crossover `r−1 ≈ h` be replaced by a smooth blend, or by a
  near-singular rule that works everywhere?
