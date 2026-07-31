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
// source coincident with a surface target, handled by self_potential() below.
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
// Self-interaction contribution for a source point coincident with the
// target point, obtained by analytically integrating G over the point's
// own control-area patch (approximated as a spherical cap of area
// areas[i]). gamma_star is the cap's angular radius:
//
//   gamma_star = arccos(1 - areas[i] / (2*pi))
//
//   Psi_self = 1/2 * [ 4*sin(gamma_star/2)
//              + (1 - cos(gamma_star)) * (ln(sin(gamma_star/2)) - 1/2) ]
//
// Only shell 0 (r_t = 1) needs this: for r_t > 1 the kernel is bounded, since
// R >= r_t - 1 > 0 for every source point.
// ---------------------------------------------------------------------------
static double self_potential(double area) {
  const double gamma_star = std::acos(1.0 - area / (2.0 * M_PI));
  const double half_gamma = 0.5 * gamma_star;

  return 0.5 * (4.0 * std::sin(half_gamma) +
                (1.0 - std::cos(gamma_star)) *
                    (std::log(std::sin(half_gamma)) - 0.5));
}

// ---------------------------------------------------------------------------
// Evaluate the boundary integral at every target point of the 3-D grid:
//
//   Psi(r_k * x_i) = 1/(4*pi) * sum_j  grad_r[j] * G(x_j, r_k*x_i) * areas[j]
//
// The sources x_j always lie on the unit sphere; the targets sweep every shell.
// This is a direct O(n_radial * N^2) quadrature sum. On shell 0 the j == i term,
// where G is singular, is replaced by the analytic self-interaction.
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

  state.potential.assign(static_cast<std::size_t>(n_targets), 0.0);

#pragma omp parallel for schedule(static) default(none)                        \
    shared(N, n_radial, n_targets, inv4pi, state)
  for (int t = 0; t < n_targets; ++t) {
    // Inverse of idx3(k, i, N): the flattening is shell-major.
    const int k = t / N; // shell index
    const int i = t % N; // surface point index

    const double rk = state.radii[k];
    const bool on_surface = (rk == 1.0);

    const double xt = rk * state.x[i];
    const double yt = rk * state.y[i];
    const double zt = rk * state.z[i];

    double sum = 0.0;
    for (int j = 0; j < N; ++j) {
      if (on_surface && i == j) {
        sum += state.grad_r[i] * self_potential(state.areas[i]);
        continue;
      }

      sum += state.grad_r[j] *
             green_function(state.x[j], state.y[j], state.z[j], xt, yt, zt) *
             state.areas[j];
    }
    state.potential[idx3(k, i, N)] = inv4pi * sum;
  }

  state.solve_residual = 0.0;
}
