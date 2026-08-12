#include "modules/tangential_field_module.hpp"
#include <cmath>
#include <stdexcept>

// Lat-lon (structured) tangential field: centered finite differences of the
// scalar potential in theta and phi, with the 1/sin(theta) metric factor on the
// azimuthal component and one-sided differences at the polar rows.
//
// Sign convention (B = -grad(psi), matching grad_r = B_r = -d(psi)/dr):
//   grad_theta = B_theta = -d(psi)/d(theta)
//   grad_phi   = B_phi   = -(1/sin(theta)) d(psi)/d(phi)
static void compute_tangential_latlon(const RunConfig &cfg, SimState &state) {
  (void)cfg;

  const int Ntheta = std::sqrt(state.point_count / 2.0);
  const int Nphi = 2 * Ntheta;
  const int N = Ntheta * Nphi;

  // Compute grid spacings
  const double dtheta = M_PI / Ntheta;
  const double dphi = 2.0 * M_PI / Nphi;

  // Initialize grad_phi and grad_theta with zeros
  state.grad_phi.assign(N, 0.0);
  state.grad_theta.assign(N, 0.0);

  // Compute finite differences for tangential field components
  // TODO: Could parallelize this
  for (int i = 0; i < Ntheta; ++i) {
    for (int j = 0; j < Nphi; ++j) {
      const int idx = i * Nphi + j;

      // grad_phi computation (longitude direction)
      int j_plus = (j + 1) % Nphi;
      int j_minus = (j - 1 + Nphi) % Nphi;

      // For the phi derivative, we use a simpler approach with direct indexing.
      // Include the 1/sin(theta) metric factor so grad_phi is the full
      // azimuthal component of the surface gradient, (1/sin(theta)) d(psi)/dphi.
      // Cell-centred grids keep all points off the poles, so sin(theta) > 0.
      const double sin_theta =
          std::sqrt(std::max(0.0, 1.0 - state.z[idx] * state.z[idx]));
      double grad_phi_val = (state.potential[i * Nphi + j_plus] -
                             state.potential[i * Nphi + j_minus]) /
                            (2.0 * dphi * sin_theta);

      // grad_theta computation (latitude direction)
      double grad_theta_val;
      if (i == 0) {
        // One-sided difference at the north pole
        grad_theta_val = (state.potential[(i + 1) * Nphi + j] -
                          state.potential[i * Nphi + j]) /
                         dtheta;
      } else if (i == Ntheta - 1) {
        // One-sided difference at the south pole
        grad_theta_val = (state.potential[i * Nphi + j] -
                          state.potential[(i - 1) * Nphi + j]) /
                         dtheta;
      } else {
        // Centered difference in theta direction
        grad_theta_val = (state.potential[(i + 1) * Nphi + j] -
                          state.potential[(i - 1) * Nphi + j]) /
                         (2.0 * dtheta);
      }

      // Store the field components: B = -grad(psi)
      state.grad_phi[idx] = -grad_phi_val;
      state.grad_theta[idx] = -grad_theta_val;
    }
  }
}

// Icosahedral (unstructured) tangential field: per-point least-squares fit of
// the surface gradient from the potential differences to each adjacent point in
// state.neighbors. The gradient is fit in the local orthonormal tangent basis
// (e_theta, e_phi); negating the fitted surface gradient gives the field
// components B_theta and B_phi (the latter already carries the 1/sin(theta)
// metric), matching the lat-lon convention B = -grad(psi).
static void compute_tangential_icosahedral(const RunConfig &cfg,
                                           SimState &state) {
  (void)cfg;

  const int N = state.point_count;

  if (static_cast<int>(state.neighbors.size()) < N) {
    throw std::runtime_error(
        "TangentialFieldModule: state.neighbors is empty/undersized for the "
        "icosahedral grid. Run the icos_grid module before tangential_field.");
  }

  state.grad_phi.assign(N, 0.0);
  state.grad_theta.assign(N, 0.0);

  const double eps = 1e-12;

  for (int i = 0; i < N; ++i) {
    const double xi = state.x[i];
    const double yi = state.y[i];
    const double zi = state.z[i];

    // Local orthonormal tangent basis at point i (unit sphere).
    // theta = colatitude (cos_theta = z), phi = atan2(y, x).
    const double cos_t = zi;
    const double sin_t = std::sqrt(std::max(0.0, 1.0 - cos_t * cos_t));

    // Local longitude. At the poles (sin_t = 0) phi is undefined; fall back to
    // the phi = 0 convention (cos_p = 1, sin_p = 0), which still yields a valid
    // orthonormal tangent basis there so the least-squares fit can run. This
    // matches the convention used by the exact tangential field.
    const double cos_p = (sin_t > eps) ? xi / sin_t : 1.0;
    const double sin_p = (sin_t > eps) ? yi / sin_t : 0.0;

    // e_theta points toward increasing colatitude, e_phi toward increasing
    // longitude; both unit length and orthogonal to the radial direction.
    const double et_x = cos_t * cos_p;
    const double et_y = cos_t * sin_p;
    const double et_z = -sin_t;

    const double ep_x = -sin_p;
    const double ep_y = cos_p;
    const double ep_z = 0.0;

    // Accumulate the symmetric 2x2 normal equations for (g_theta, g_phi):
    //   [Saa Sac][g_theta]   [Sab]
    //   [Sac Scc][g_phi  ] = [Scb]
    double Saa = 0.0, Sac = 0.0, Scc = 0.0, Sab = 0.0, Scb = 0.0;

    for (int j : state.neighbors[i]) {
      const double dx = state.x[j] - xi;
      const double dy = state.y[j] - yi;
      const double dz = state.z[j] - zi;

      const double a = dx * et_x + dy * et_y + dz * et_z; // d . e_theta
      const double c = dx * ep_x + dy * ep_y + dz * ep_z; // d . e_phi
      const double b = state.potential[j] - state.potential[i];

      Saa += a * a;
      Sac += a * c;
      Scc += c * c;
      Sab += a * b;
      Scb += c * b;
    }

    const double det = Saa * Scc - Sac * Sac;
    if (std::abs(det) < eps) {
      // Degenerate neighbor configuration; leave gradient at zero.
      continue;
    }

    // Negate the fitted surface gradient: B = -grad(psi)
    state.grad_theta[i] = -(Scc * Sab - Sac * Scb) / det;
    state.grad_phi[i] = -(Saa * Scb - Sac * Sab) / det;
  }
}

void TangentialFieldModule::execute(const RunConfig &cfg, SimState &state) {
  if (state.point_count == 0) {
    return;
  }

  if (cfg.grid_type == "uniform" || cfg.grid_type == "uniform_cos_theta") {
    compute_tangential_latlon(cfg, state);
  } else if (cfg.grid_type == "icosahedral") {
    compute_tangential_icosahedral(cfg, state);
  } else if (cfg.grid_type == "gauss_legendre") {
    // compute_tangential_latlon assumes rows equispaced in theta
    // (dtheta = pi/Ntheta). Gauss-Legendre nodes are not, so the finite
    // differences would be silently wrong rather than merely inaccurate.
    // Differentiating the kernel analytically supersedes this path; until
    // then, run exact_tangential_field or omit the module on this grid.
    throw std::runtime_error(
        "TangentialFieldModule: grid_type 'gauss_legendre' is not supported. "
        "The finite-difference path assumes rows equispaced in theta, which "
        "Gauss-Legendre nodes are not. Use 'exact_tangential_field', or drop "
        "tangential_field from the pipeline on this grid.");
  } else {
    throw std::runtime_error(
        "TangentialFieldModule: unsupported grid_type '" + cfg.grid_type +
        "'. Supported: 'uniform', 'uniform_cos_theta', 'icosahedral'.");
  }
}
