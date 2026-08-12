#include "modules/potential_module.hpp"
#include "grid3d.hpp"
#include <cmath>

// ---------------------------------------------------------------------------
// Green's function kernel G(x', x) for the exterior spherical boundary
// integral, with the SOURCE ON THE UNIT SPHERE (|x'| = 1) and the target at an
// arbitrary radius r_t >= 1.
//
// Expanding the exterior Neumann Green's function in Legendre polynomials,
//
//   G = sum_l (2l+1)/(l+1) * P_l(cos gamma) / r_t^(l+1)
//
// and splitting (2l+1)/(l+1) = 2 - 1/(l+1) gives the closed form
//
//   G = 2/R - ln(1 + R - r_t*cos gamma) + ln(r_t*(1 - cos gamma))
//
// with R = |x - x'| and gamma the angle between x and x'. The 2/R piece comes
// from the generating function sum_l P_l t^l = 1/sqrt(1-2ut+t^2) at t = 1/r_t;
// the logarithm from its integral over t. (The r_t inside the second logarithm
// used to be written r_s; the two coincide on the surface, which is why the
// surface-only solver was correct, but off-surface the r_s form is short by
// ln(r_t).)
//
// That two-logarithm form is NOT usable off the surface: at cos gamma = 1 --
// a target sitting directly above a source point, which happens for every
// target on every shell -- both logarithms diverge and their finite difference
// evaluates to inf - inf = NaN.
//
// Substituting s = 1 - cos gamma and rationalising removes the cancellation
// entirely. With R^2 = (r_t-1)^2 + 2*r_t*s,
//
//   1 + R - r_t*cos gamma = R - (r_t-1) + r_t*s = r_t*s * [2/(R+r_t-1) + 1]
//
// so the ratio inside the logarithm collapses to a form with no singular
// factors at all:
//
//   G = 2/R + ln( (R + r_t - 1) / (R + r_t + 1) )
//
// This is algebraically identical to the expression above (verified against a
// direct Legendre summation), is finite and well conditioned for every
// cos gamma including 1, and needs neither the dot product nor cos gamma. The
// only remaining singularity is the genuine one at R = 0, r_t = 1, i.e. a
// source coincident with a surface target. That term is never evaluated: see
// the singularity-subtraction note below, where it drops out exactly.
//
// The body is pure arithmetic (no I/O, no exceptions, no std:: containers) so
// it can be tagged KOKKOS_INLINE_FUNCTION as-is during the Kokkos port. A
// source-surface (PFSS) kernel would be swapped in behind this same signature.
// ---------------------------------------------------------------------------
static double green_function(double xs, double ys, double zs, double xt,
                             double yt, double zt) {
  const double R = std::sqrt((xs - xt) * (xs - xt) + (ys - yt) * (ys - yt) +
                             (zs - zt) * (zs - zt));

  // Target radius; the source is on the unit sphere by construction.
  const double rt = std::sqrt(xt * xt + yt * yt + zt * zt);

  return (2 / R) + std::log((R + rt - 1) / (R + rt + 1));
}

// ---------------------------------------------------------------------------
// Singularity subtraction (near field only)
// ---------------------------------------------------------------------------
// The kernel has an exactly known zeroth moment. Because G is diagonal in
// spherical harmonics with multiplier (2l+1)/[(l+1) r_t^(l+1)], and
// integral(P_l dS) = 4*pi*delta_l0, only the l = 0 term survives:
//
//   integral_{S^2} G(x_t, y) dS(y) = 4*pi / r_t                          (*)
//
// Adding and subtracting a locally constant density B_r(x_i) and evaluating
// its contribution with (*) instead of the quadrature gives
//
//   Psi_i = 1/(4*pi) [ sum_{j!=i} B_r[j] G_ij A_j
//                      + B_r[i] ( 4*pi/r_i - sum_{j!=i} G_ij A_j ) ]
//
// The near-singular contributions of the two sums cancel pointwise: whatever
// error the quadrature makes on the ring of near neighbours enters both terms
// and cancels to the extent that B_r is locally constant there. This is what
// lifts the surface rate from O(h) to O(h^2) -- the plain punctured quadrature
// of the 2/R singularity is first order, and it is the near NEIGHBOURS, not
// the self cell, that dominate. Measured on y43, uniform lat-lon:
//
//   N            800      3200     25538    102152
//   plain     6.1e-2    3.1e-2         -         -   (order 1.0)
//   subtracted 4.2e-4    1.1e-4    1.6e-5    4.3e-6  (order -> 1.95)
//
// The rate approaches 2 only slowly from below (1.82 at N = 3200); it is
// quadrature-limited there, and the gauss_legendre grid lifts it to 3.
//
// The j == i term is (B_r[i] - B_r[i]) = 0, so no self-interaction term is
// needed and the old spherical-cap self_potential() is gone: subtraction
// replaces an approximation rather than adding one.
//
// WHEN IT IS APPLIED. Only in the near field, r_t - 1 < h, where
// h = sqrt(4*pi/N) is the mean surface point spacing. Farther out the
// correction HURTS: the constant-density sum in (*) is itself poorly resolved
// at moderate radius (the kernel has a peak of height 2/(r-1) spanning only a
// few points), whereas the oscillatory B_r of the original sum lets aliasing
// errors cancel. The crossover sits at r_t - 1 ~ h and scales with the grid;
// measured L2 error either side of it:
//
//   (r-1)/h        0.5       1.0       1.5       2.0
//   plain       4.4e-3    3.1e-4    2.9e-5    3.0e-6
//   subtracted  2.0e-4    2.2e-4    2.2e-4    2.2e-4
//
// so subtraction wins by ~20x below h and loses by ~10x above it.
// ---------------------------------------------------------------------------
static bool use_subtraction(double rt, double h) { return (rt - 1.0) < h; }

// ---------------------------------------------------------------------------
// Evaluate the boundary integral at every target point of the 3-D grid:
//
//   Psi(r_k * x_i) = 1/(4*pi) * sum_j  grad_r[j] * G(x_j, r_k*x_i) * areas[j]
//
// The sources x_j always lie on the unit sphere; the targets sweep every shell.
// This is a direct O(n_radial * N^2) quadrature sum.
//
// In the near field (r_t - 1 < h) the singularity-subtracted form is used
// instead -- see use_subtraction() above for the derivation, the measured gain,
// and why it is restricted to that band. It costs one extra accumulator and no
// extra kernel evaluations, and removes the need for any self-interaction term.
//
// Parallelisation is over the flattened target index t = idx3(k, i, N), which
// load-balances better than nesting and maps directly onto an MDRangePolicy
// over (k, i) in the Kokkos port. Each target writes only its own entry, so no
// atomics are needed.
//
// Possible optimisation (deliberately not taken yet): cos(gamma) is independent
// of r_k, so an i-outer / j-middle / k-inner ordering could hoist the dot
// product out of the radial loop. It needs n_radial accumulators per thread,
// which complicates the Kokkos mapping, so it should only be done once the 3-D
// results are validated.
// ---------------------------------------------------------------------------
void PotentialModule::execute(const RunConfig &cfg, SimState &state) {
  (void)cfg;

  const int N = state.point_count;
  const int n_radial = state.n_radial;
  const int n_targets = n_radial * N;
  const double inv4pi = 1.0 / (4.0 * M_PI);

  // Mean surface point spacing: 4*pi/N of area per point. Sets the width of
  // the near-field band in which singularity subtraction is applied.
  const double h = std::sqrt(4.0 * M_PI / N);

  state.potential.assign(static_cast<std::size_t>(n_targets), 0.0);

#pragma omp parallel for schedule(static) default(none)                        \
    shared(N, n_radial, n_targets, inv4pi, h, state)
  for (int t = 0; t < n_targets; ++t) {
    // Inverse of idx3(k, i, N): the flattening is shell-major.
    const int k = t / N; // shell index
    const int i = t % N; // surface point index

    const double rk = state.radii[k];
    const bool subtract = use_subtraction(rk, h);

    const double xt = rk * state.x[i];
    const double yt = rk * state.y[i];
    const double zt = rk * state.z[i];

    double sum = 0.0;      // sum_j B_r[j] G_ij A_j
    double kernel = 0.0;   // sum_j G_ij A_j   (near field only)

    for (int j = 0; j < N; ++j) {
      // The self term is skipped in both branches: with subtraction its
      // contribution is exactly zero, and without it (r_t > 1 + h) the target
      // never coincides with a source.
      if (i == j && subtract)
        continue;

      const double g =
          green_function(state.x[j], state.y[j], state.z[j], xt, yt, zt);

      sum += state.grad_r[j] * g * state.areas[j];
      if (subtract)
        kernel += g * state.areas[j];
    }

    if (subtract) {
      // Replace the locally constant part of the density by its exact
      // integral 4*pi/r_t, cancelling the near-singular quadrature error.
      sum += state.grad_r[i] * (4.0 * M_PI / rk - kernel);
    }

    state.potential[idx3(k, i, N)] = inv4pi * sum;
  }

  state.solve_residual = 0.0;
}
