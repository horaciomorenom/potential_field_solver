#include "modules/exact_tangential_field_module.hpp"
#include <cmath>
#include <stdexcept>

// ---------------------------------------------------------------------------
// Exact tangential components of the magnetic field B = -grad(psi) on the
// unit sphere. The convention matches TangentialFieldModule (and the radial
// convention grad_r = B_r = -d(psi)/dr):
//
//   grad_theta = B_theta = -d(psi)/d(theta)
//   grad_phi   = B_phi   = -(1/sin(theta)) d(psi)/d(phi)
//
// The 1/sin(theta) metric factor makes grad_phi the full azimuthal component
// of the field. Cell-centred lat-lon grids keep all points off the
// poles, so sin(theta) > 0 everywhere.
//
// On the unit sphere: x = sin(theta) cos(phi), y = sin(theta) sin(phi),
//                     z = cos(theta), so theta = acos(z), phi = atan2(y, x).
// ---------------------------------------------------------------------------

// ---------------------------------------------------------------------------
// z-aligned dipole:  psi = cos(theta) = z
//   B_theta = -d(psi)/d(theta) = sin(theta)
//   B_phi   = -d(psi)/d(phi)   = 0
// ---------------------------------------------------------------------------
static void exact_tangential_dipole(SimState &state) {
  for (int i = 0; i < state.point_count; ++i) {
    const double z = state.z[i];
    const double sin_theta = std::sqrt(std::max(0.0, 1.0 - z * z));
    state.grad_theta[i] = sin_theta;
    state.grad_phi[i] = 0.0;
  }
}

// ---------------------------------------------------------------------------
// Tilted dipole (alpha = 45 deg from +z toward +x):
//   psi = sin(alpha) x + cos(alpha) z
//       = sin(alpha) sin(theta) cos(phi) + cos(alpha) cos(theta)
//   B_theta = -d(psi)/d(theta)
//           = cos(alpha) sin(theta) - sin(alpha) cos(theta) cos(phi)
//   B_phi   = -(1/sin(theta)) d(psi)/d(phi) = sin(alpha) sin(phi)
// ---------------------------------------------------------------------------
static void exact_tangential_tilted_dipole(SimState &state,
                                           double tilt_deg = 45.0) {
  const double tilt = tilt_deg * M_PI / 180.0;
  const double ca = std::cos(tilt);
  const double sa = std::sin(tilt);
  for (int i = 0; i < state.point_count; ++i) {
    const double x = state.x[i];
    const double y = state.y[i];
    const double z = state.z[i];
    const double sin_theta = std::sqrt(std::max(0.0, 1.0 - z * z));
    const double cos_phi = (sin_theta > 0.0) ? x / sin_theta : 1.0;
    const double sin_phi = (sin_theta > 0.0) ? y / sin_theta : 0.0;
    // cos(theta) = z
    state.grad_theta[i] = ca * sin_theta - sa * z * cos_phi;
    // -(1/sin(theta)) d(psi)/dphi; the sin(theta) cancels analytically here.
    state.grad_phi[i] = sa * sin_phi;
  }
}

// ---------------------------------------------------------------------------
// Shifted dipole at r0 = (1/2, 0, 0), m = z_hat:
//   psi = z / D^3,  D = |r - r0| = sqrt((x-1/2)^2 + y^2 + z^2)
//
// With q a tangential coordinate (theta or phi):
//   B_q = -d(psi)/dq = 3 z D^-5 [ (x-x0) x_q + y y_q + z z_q ] - D^-3 z_q
// where, on the unit sphere,
//   x_theta = cos(theta) cos(phi),  x_phi = -sin(theta) sin(phi)
//   y_theta = cos(theta) sin(phi),  y_phi =  sin(theta) cos(phi)
//   z_theta = -sin(theta),          z_phi =  0
// ---------------------------------------------------------------------------
static void exact_tangential_shifted_dipole(SimState &state) {
  const double x0 = 0.5;
  for (int i = 0; i < state.point_count; ++i) {
    const double x = state.x[i];
    const double y = state.y[i];
    const double z = state.z[i];
    const double dx = x - x0;

    const double sin_theta = std::sqrt(std::max(0.0, 1.0 - z * z));
    const double cos_theta = z;
    const double cos_phi = (sin_theta > 0.0) ? x / sin_theta : 1.0;
    const double sin_phi = (sin_theta > 0.0) ? y / sin_theta : 0.0;

    const double D = std::sqrt(dx * dx + y * y + z * z);
    const double D3 = D * D * D;
    const double D5 = D3 * D * D;

    // theta derivatives of the cartesian coordinates
    const double x_th = cos_theta * cos_phi;
    const double y_th = cos_theta * sin_phi;
    const double z_th = -sin_theta;
    // phi derivatives of the cartesian coordinates
    const double x_ph = -sin_theta * sin_phi;
    const double y_ph = sin_theta * cos_phi;
    const double z_ph = 0.0;

    const double dot_th = dx * x_th + y * y_th + z * z_th;
    // dot_ph = dx*x_ph + y*y_ph + z*z_ph factors as sin_theta * x0 * sin_phi,
    // so the 1/sin(theta) metric factor cancels analytically. Using the
    // cancelled form keeps grad_phi finite at the poles (sin_theta = 0), where
    // it conventionally vanishes (sin_phi = 0 via the phi = 0 fallback).
    (void)x_ph;
    (void)y_ph;
    (void)z_ph;

    state.grad_theta[i] = 3.0 * z * dot_th / D5 - z_th / D3;
    // -(1/sin(theta)) d(psi)/dphi, with the sin(theta) cancelled.
    state.grad_phi[i] = 3.0 * z * x0 * sin_phi / D5;
  }
}

// ---------------------------------------------------------------------------
// Real spherical harmonic Y_4^3:
//   psi = cos(theta) sin^3(theta) cos(3*phi)
//   B_theta = -d(psi)/d(theta)
//           = sin^2(theta) (sin^2(theta) - 3 cos^2(theta)) cos(3*phi)
//   B_phi   = -(1/sin(theta)) d(psi)/d(phi)
//           = 3 cos(theta) sin^2(theta) sin(3*phi)
//
// Both components carry a sin^2(theta) factor, so they vanish smoothly at the
// poles and the 1/sin(theta) metric factor never blows up.
// ---------------------------------------------------------------------------
static void exact_tangential_y43(SimState &state) {
  for (int i = 0; i < state.point_count; ++i) {
    const double x = state.x[i];
    const double y = state.y[i];
    const double z = state.z[i];
    const double sin2_theta = std::max(0.0, 1.0 - z * z);
    const double sin_theta = std::sqrt(sin2_theta);
    const double cos_phi = (sin_theta > 0.0) ? x / sin_theta : 1.0;
    const double sin_phi = (sin_theta > 0.0) ? y / sin_theta : 0.0;
    // triple-angle identities: cos(3p) = cos p (4 cos^2 p - 3),
    //                          sin(3p) = sin p (3 - 4 sin^2 p)
    const double cos_3phi = cos_phi * (4.0 * cos_phi * cos_phi - 3.0);
    const double sin_3phi = sin_phi * (3.0 - 4.0 * sin_phi * sin_phi);
    state.grad_theta[i] = sin2_theta * (sin2_theta - 3.0 * z * z) * cos_3phi;
    state.grad_phi[i] = 3.0 * z * sin2_theta * sin_3phi;
  }
}

void ExactTangentialFieldModule::execute(const RunConfig &cfg,
                                         SimState &state) {
  if (state.point_count == 0)
    return;

  const std::string &bc = cfg.boundary_conds;

  if (bc == "dipole")
    exact_tangential_dipole(state);
  else if (bc == "tilted_dipole")
    exact_tangential_tilted_dipole(state);
  else if (bc == "shifted_dipole")
    exact_tangential_shifted_dipole(state);
  else if (bc == "y43")
    exact_tangential_y43(state);
  else
    throw std::runtime_error("exact_tangential_field only supports dipole / "
                             "tilted_dipole / shifted_dipole / y43, got: \"" +
                             bc + "\"");
}
