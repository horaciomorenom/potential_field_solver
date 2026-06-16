#include "modules/tangential_field_module.hpp"
#include <cmath>
#include <stdexcept>

void TangentialFieldModule::execute(const RunConfig &cfg, SimState &state) {
  // Check that this module is not used with icosahedral grids
  bool using_icos_grid = false;
  for (const auto &module_name : cfg.modules) {
    if (module_name == "icos_grid") {
      using_icos_grid = true;
      break;
    }
  }

  if (using_icos_grid) {
    throw std::runtime_error(
        "TangentialFieldModule: Cannot be used with icosahedral grids. "
        "Please remove 'icos_grid' from the modules list in the namelist.");
  }

  // Check that this module is used with lat-lon grid types
  if (cfg.grid_type != "uniform" && cfg.grid_type != "uniform_cos_theta") {
    throw std::runtime_error(
        "TangentialFieldModule: This module only supports lat-lon grids. "
        "Please use either 'uniform' or 'uniform_cos_theta' for grid_type.");
  }

  if (state.point_count == 0) {
    return;
  }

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

      // Store computed values
      state.grad_phi[idx] = grad_phi_val;
      state.grad_theta[idx] = grad_theta_val;
    }
  }
}
