#include "modules/potential_module.hpp"
#include "greens.hpp"
#include "grid3d.hpp"
#include "pfss_validation.hpp"
#include <cmath>

// The Green's function kernel and its derivation live in greens.hpp, shared
// with the field-line tracer.

// ---------------------------------------------------------------------------
// Singularity subtraction (near field only)
// ---------------------------------------------------------------------------
// The kernel has an exactly known zeroth moment. Because G is diagonal in
// spherical harmonics with multiplier (2l+1)/[(l+1) r_t^(l+1)], and
// integral(P_l dS) = 4*pi*delta_l0, only the l = 0 term survives:
//
//   integral_{S^2} G(x_t, y) dS(y) = 4*pi / r_t                          (*)
//
// With a source surface the same argument gives 4*pi*(1/r_t - 1/R_ss), since
// the PFSS multiplier at l = 0 is M_0 = 1/r - 1/R_ss. That is the only line
// below that changes; see green_moment() in greens.hpp.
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
// so subtraction wins by ~20x below h and loses by ~10x above it. The band
// criterion itself (use_subtraction) lives in greens.hpp.
// ---------------------------------------------------------------------------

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
  const double rss = cfg.source_surface_radius;
  validate_source_surface(rss, state.radii, "PotentialModule");

  const int N = state.point_count;
  const int n_radial = state.n_radial;
  const std::size_t n_targets =
      static_cast<std::size_t>(n_radial) * static_cast<std::size_t>(N);
  const double inv4pi = 1.0 / (4.0 * M_PI);

  // Mean surface point spacing: 4*pi/N of area per point. Sets the width of
  // the near-field band in which singularity subtraction is applied.
  const double h = std::sqrt(4.0 * M_PI / N);

  state.potential.assign(n_targets, 0.0);

  // One correction workspace per thread, reused across targets rather than
  // rebuilt on the stack each iteration (it is a few KB).
#pragma omp parallel default(none)                                             \
    shared(N, n_radial, n_targets, inv4pi, h, rss, state)
  {
    SourceSurface ss;

#pragma omp for schedule(guided)
  for (std::size_t t = 0; t < n_targets; ++t) {
    // Inverse of idx3(k, i, N): the flattening is shell-major.
    const int k = static_cast<int>(t / static_cast<std::size_t>(N)); // shell index
    const int i = static_cast<int>(t % static_cast<std::size_t>(N)); // surface point index

    const double rk = state.radii[k];
    const bool subtract = use_subtraction(rk, h);

    // PFSS correction coefficients depend only on the radius, so they are
    // built once per target and reused across the whole O(N) source loop.
    // Inactive (and free) when source_surface_radius is unset.
    ss_init(ss, rss, rk);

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

      // The plain kernel is called directly when no source surface is set, so
      // that path stays bit-for-bit identical to the pre-PFSS solver rather
      // than merely algebraically equal.
      const double g =
          ss.active()
              ? green_function_precomp(state.x[j], state.y[j], state.z[j], xt,
                                       yt, zt, rk, state.x[i], state.y[i],
                                       state.z[i], ss)
              : green_function_precomp(state.x[j], state.y[j], state.z[j], xt,
                                       yt, zt, rk);

      sum += state.grad_r[j] * g * state.areas[j];
      if (subtract)
        kernel += g * state.areas[j];
    }

    if (subtract) {
      // Replace the locally constant part of the density by its exact
      // integral, cancelling the near-singular quadrature error. With a source
      // surface that moment is 4*pi*(1/r_t - 1/R_ss); see green_moment.
      sum += state.grad_r[i] * (green_moment(rk, rss) - kernel);
    }

    state.potential[idx3(k, i, N)] = inv4pi * sum;
  }
  } // omp parallel

  state.solve_residual = 0.0;
}
