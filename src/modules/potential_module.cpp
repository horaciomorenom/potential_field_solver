#include "modules/potential_module.hpp"
#include <cmath>

// ---------------------------------------------------------------------------
// Green's function kernel G(x', x) for the spherical boundary integral.
// x' = source point (xs, ys, zs), x = target point (xt, yt, zt).
// ---------------------------------------------------------------------------
static double green_function(double xs, double ys, double zs, double xt,
                             double yt, double zt) {
  const double r = std::sqrt((xs - xt) * (xs - xt) + (ys - yt) * (ys - yt) +
                             (zs - zt) * (zs - zt));

  // vector radii
  const double rs = std::sqrt(xs * xs + ys * ys + zs * zs);
  const double rt = std::sqrt(xt * xt + yt * yt + zt * zt);

  // cos(gamma) angle between r_s and r_t
  const double cos_gamma = (1 / (rs * rt)) * (xs * xt + ys * yt + zs * zt);

  return (2 / r) -
         (std::log(1 + r - rt * cos_gamma) - std::log((1 - cos_gamma) * rs));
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
// ---------------------------------------------------------------------------
static double self_potential(double area) {
  const double gamma_star = std::acos(1.0 - area / (2.0 * M_PI));
  const double half_gamma = 0.5 * gamma_star;

  return 0.5 * (4.0 * std::sin(half_gamma) +
                (1.0 - std::cos(gamma_star)) *
                    (std::log(std::sin(half_gamma)) - 0.5));
}

// ---------------------------------------------------------------------------
// Evaluate the boundary integral at every grid vertex:
//
//   Psi(x_i) = 1/(4*pi) * sum_j  grad_r[j] * G(x_j, x_i) * areas[j]
//
// This is a direct O(N^2) quadrature sum. The j == i term, where G is
// singular, is replaced by the analytic self-interaction contribution.
// ---------------------------------------------------------------------------
void PotentialModule::execute(const RunConfig &cfg, SimState &state) {
  const int N = state.point_count;
  const double inv4pi = 1.0 / (4.0 * M_PI);

#pragma omp parallel for schedule(static) default(none) shared(N, inv4pi, state)
  for (int i = 0; i < N; ++i) {
    double sum = 0.0;
    for (int j = 0; j < N; ++j) {
      if (i == j) {
        sum += state.grad_r[i] * self_potential(state.areas[i]);
        continue;
      }

      sum += state.grad_r[j] *
             green_function(state.x[j], state.y[j], state.z[j], state.x[i],
                            state.y[i], state.z[i]) *
             state.areas[j];
    }
    state.potential[i] = inv4pi * sum;
  }

  state.solve_residual = 0.0;
}
