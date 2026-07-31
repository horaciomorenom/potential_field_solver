#include "modules/latlon_grid_module.hpp"
#include <cmath>
#include <stdexcept>
#include <vector>

// ---------------------------------------------------------------------------
// Gauss-Legendre nodes and weights on [-1, 1], returned in DESCENDING order of
// the node so the resulting grid runs north-to-south like the other lat-lon
// grids.
//
// Roots of P_n are found by Newton's method from the standard initial guess
// x_i = cos(pi*(i + 0.75)/(n + 0.5)), with P_n and P_n' evaluated by the usual
// three-term recurrence. Weights are w_i = 2 / [(1 - x_i^2) P_n'(x_i)^2].
//
// The rule integrates polynomials in mu = cos(theta) of degree <= 2n-1
// exactly, hence every spherical harmonic up to that degree. This is what the
// equiangular grid does not do: its sin(theta)*dtheta weights are the midpoint
// rule, which is only second order and fails already at degree l = 2.
// ---------------------------------------------------------------------------
static void gauss_legendre(int n, std::vector<double> &nodes,
                           std::vector<double> &weights) {
  nodes.assign(n, 0.0);
  weights.assign(n, 0.0);

  // P_n(x) and P_n'(x) by the three-term recurrence.
  auto legendre = [n](double x, double &p, double &dp) {
    double p1 = 1.0, p2 = 0.0;
    for (int k = 0; k < n; ++k) {
      const double p3 = p2;
      p2 = p1;
      p1 = ((2.0 * k + 1.0) * x * p2 - k * p3) / (k + 1.0);
    }
    p = p1;
    // P_n'(x) = n (x P_n - P_{n-1}) / (x^2 - 1)
    dp = n * (x * p1 - p2) / (x * x - 1.0);
  };

  for (int i = 0; i < n; ++i) {
    // Initial guess, then Newton iteration on P_n(x) = 0.
    double x = std::cos(M_PI * (i + 0.75) / (n + 0.5));
    double p = 0.0, dp = 1.0;

    for (int it = 0; it < 100; ++it) {
      legendre(x, p, dp);
      const double dx = -p / dp;
      x += dx;
      if (std::abs(dx) < 1e-15)
        break;
    }

    // Evaluate the derivative at the converged root for the weight.
    legendre(x, p, dp);
    nodes[i] = x;
    weights[i] = 2.0 / ((1.0 - x * x) * dp * dp);
  }

  // The guess above already yields x descending in i (x_0 nearest +1), which
  // is the north-to-south ordering the other grids use.
}

// ---------------------------------------------------------------------------
// LatLonGridModule: 2-D latitude-longitude grid on the unit sphere.
//
// Grid dimensions are derived from cfg.point_count (≈ N) by choosing
//   Ntheta = round(sqrt(N/2)),  Nphi = 2*Ntheta
// so that Nphi/Ntheta = 2 matches the 2:1 aspect ratio of the sphere.
// Points are cell-centred in each direction to avoid the poles.
//
// Supported cfg.grid_type values
// --------------------------------
//   "uniform"           – uniform spacing in colatitude theta ∈ (0, π)
//                         area weight = sin(θ_i) · dθ · dφ
//
//   "uniform_cos_theta" – uniform spacing in cos(θ) ∈ (-1, 1) (equal-area)
//                         area weight = d(cos θ) · dφ  (identical for all
//                         cells)
//
//   "gauss_legendre"    – Gauss-Legendre nodes in cos(θ), uniform in φ
//                         area weight = w_i · dφ. Exact for spherical
//                         harmonics up to degree 2·Ntheta−1, where the other
//                         two rules are only second order.
//
// Note that "uniform" and "uniform_cos_theta" are midpoint rules, NOT
// Gauss-Legendre: neither integrates a constant exactly (their weights sum to
// 4π only to O(h²)), and both already err at degree l = 2.
// ---------------------------------------------------------------------------
void LatLonGridModule::execute(const RunConfig &cfg, SimState &state) {
  // Derive grid dimensions: Nphi = 2*Ntheta, total ≈ cfg.point_count
  const int Ntheta = std::max(
      1, static_cast<int>(std::round(std::sqrt(cfg.point_count / 2.0))));
  const int Nphi = 2 * Ntheta;
  const int N = Ntheta * Nphi;

  state.point_count = N;
  state.n_surface = N;
  state.x.resize(N);
  state.y.resize(N);
  state.z.resize(N);
  state.areas.resize(N);
  state.potential.assign(N, 0.0);
  state.grad_r.assign(N, 0.0);
  state.grad_phi.assign(N, 0.0);
  state.grad_theta.assign(N, 0.0);

  const double dtheta = M_PI / Ntheta;
  const double dphi = 2.0 * M_PI / Nphi;

  if (cfg.grid_type == "uniform") {
    // ----------------------------------------------------------------
    // Uniform in theta: theta_i = (i+0.5)*dtheta,  phi_j = j*dphi
    // dA = sin(theta_i) * dtheta * dphi
    // ----------------------------------------------------------------
    for (int i = 0; i < Ntheta; ++i) {
      const double theta = (i + 0.5) * dtheta;
      const double stheta = std::sin(theta);
      const double ctheta = std::cos(theta);
      const double area = stheta * dtheta * dphi;

      for (int j = 0; j < Nphi; ++j) {
        const double phi = j * dphi;
        const int idx = i * Nphi + j;

        state.x[idx] = stheta * std::cos(phi);
        state.y[idx] = stheta * std::sin(phi);
        state.z[idx] = ctheta;
        state.areas[idx] = area;
      }
    }
  } else if (cfg.grid_type == "uniform_cos_theta") {
    // ----------------------------------------------------------------
    // Uniform in cos(theta): equal-area in the polar direction.
    // cos_theta_i = 1 - (i+0.5)*d_cos,  d_cos = 2/Ntheta
    // dA = d_cos * dphi  (constant for every cell)
    // ----------------------------------------------------------------
    const double d_cos = 2.0 / Ntheta;
    const double area = d_cos * dphi;

    for (int i = 0; i < Ntheta; ++i) {
      const double cos_theta = 1.0 - (i + 0.5) * d_cos;
      const double sin_theta =
          std::sqrt(std::max(0.0, 1.0 - cos_theta * cos_theta));

      for (int j = 0; j < Nphi; ++j) {
        const double phi = j * dphi;
        const int idx = i * Nphi + j;

        state.x[idx] = sin_theta * std::cos(phi);
        state.y[idx] = sin_theta * std::sin(phi);
        state.z[idx] = cos_theta;
        state.areas[idx] = area;
      }
    }
  } else if (cfg.grid_type == "gauss_legendre") {
    // ----------------------------------------------------------------
    // Gauss-Legendre in cos(theta), uniform in phi.
    // cos_theta_i = i-th GL node,  dA = w_i * dphi
    //
    // Exact for spherical harmonics up to degree 2*Ntheta-1, versus the
    // second-order midpoint rule of "uniform". This only pays off once
    // the singular near field is handled by singularity subtraction in
    // PotentialModule -- on its own it changes nothing, because the
    // O(h) singular error dominates the O(h^2) quadrature error.
    // ----------------------------------------------------------------
    std::vector<double> mu, w;
    gauss_legendre(Ntheta, mu, w);

    for (int i = 0; i < Ntheta; ++i) {
      const double cos_theta = mu[i];
      const double sin_theta =
          std::sqrt(std::max(0.0, 1.0 - cos_theta * cos_theta));
      const double area = w[i] * dphi;

      for (int j = 0; j < Nphi; ++j) {
        const double phi = j * dphi;
        const int idx = i * Nphi + j;

        state.x[idx] = sin_theta * std::cos(phi);
        state.y[idx] = sin_theta * std::sin(phi);
        state.z[idx] = cos_theta;
        state.areas[idx] = area;
      }
    }
  } else {
    throw std::runtime_error("LatLonGridModule: unknown grid_type: " +
                             cfg.grid_type +
                             ". Supported: 'uniform', 'uniform_cos_theta', "
                             "'gauss_legendre'.");
  }
}
