#include "modules/exact_potential_module.hpp"
#include "greens.hpp"
#include "grid3d.hpp"
#include "pfss_validation.hpp"
#include <cmath>
#include <stdexcept>

// ---------------------------------------------------------------------------
// Analytic exterior solutions, evaluated on every shell of the 3-D grid.
//
// state.x/y/z are unit DIRECTIONS on the source surface; the physical target is
// r_k * (x, y, z). A degree-l harmonic decays as
//
//   psi_l(r) = Y_l(theta, phi) / r^(l+1)
//
// so each surface expression below simply picks up its 1/r^(l+1) factor. With a
// single shell at r = 1 (the default) these reduce exactly to the previous
// surface-only formulas.
// ---------------------------------------------------------------------------

namespace {

// Radial factor multiplying the r = 1 expression of a degree-l harmonic
// potential: psi = (l+1) M_l(r) Y_l.
//
// The open branch reproduces the historical 1/r^(l+1) expressions verbatim
// (rather than routing through ss_multiplier and multiplying by l+1) so that
// runs without a source surface stay bit-for-bit reproducible.
double radial_factor(int l, double r, double rss) {
  if (rss <= 0.0) {
    // Built as a single reciprocal of the accumulated power, matching the
    // original 1.0/(r*r) and 1.0/(r*r*r*r*r) literally -- repeated division
    // would round differently in the last ulp.
    double rp = 1.0;
    for (int p = 0; p <= l; ++p)
      rp *= r;
    return 1.0 / rp;
  }
  double M, dM;
  ss_multiplier(l, r, rss, M, dM);
  return (l + 1) * M;
}

} // namespace

// ---------------------------------------------------------------------------
// Scalar potential of a z-aligned magnetic dipole (l = 1).
//
//   psi(r) = (m . r_hat) / r^2
//
// With m = |m| z_hat and |m|/(4*pi) = 1:  psi = cos(theta) / r^2 = z / r^2
// ---------------------------------------------------------------------------
static void exact_dipole(SimState &state, double rss) {
  const int N = state.n_surface;
  for (int k = 0; k < state.n_radial; ++k) {
    const double r = state.radii[k];
    const double f = radial_factor(1, r, rss); // 1/r^2 when open
    for (int i = 0; i < N; ++i)
      state.potential[idx3(k, i, N)] = state.z[i] * f;
  }
}

// ---------------------------------------------------------------------------
// Scalar potential of a tilted dipole (alpha = 45 deg from +z toward +x), l = 1.
// m_hat = sin(alpha) x_hat + cos(alpha) z_hat, so:
//   psi = (m_hat . r_hat) / r^2 = (x*sin(alpha) + z*cos(alpha)) / r^2
// ---------------------------------------------------------------------------
static void exact_tilted_dipole(SimState &state, double rss,
                                double tilt_deg = 45.0) {
  const double tilt = tilt_deg * M_PI / 180.0;
  const double ct = std::cos(tilt);
  const double st = std::sin(tilt);
  const int N = state.n_surface;

  for (int k = 0; k < state.n_radial; ++k) {
    const double r = state.radii[k];
    const double f = radial_factor(1, r, rss); // 1/r^2 when open
    for (int i = 0; i < N; ++i)
      state.potential[idx3(k, i, N)] =
          (st * state.x[i] + ct * state.z[i]) * f;
  }
}

// ---------------------------------------------------------------------------
// Scalar potential of a shifted dipole at r0 = (1/2, 0, 0), m = z_hat.
//
//   psi(r) = z_target / D^3,  D = |r_target - r0|
//
// This one is genuinely three-dimensional: it is harmonic everywhere outside
// the source point, so it is evaluated from the physical target coordinates
// rather than by scaling a surface value.
// ---------------------------------------------------------------------------
static void exact_shifted_dipole(SimState &state) {
  const double x0 = 0.5;
  const int N = state.n_surface;

  for (int k = 0; k < state.n_radial; ++k) {
    const double r = state.radii[k];
    for (int i = 0; i < N; ++i) {
      const double dx = r * state.x[i] - x0;
      const double y = r * state.y[i];
      const double z = r * state.z[i];
      const double D = std::sqrt(dx * dx + y * y + z * z);
      state.potential[idx3(k, i, N)] = z / (D * D * D);
    }
  }
}

// ---------------------------------------------------------------------------
// Real spherical harmonic Y_4^3 (unnormalised), l = 4:
//
//   psi = Y_4^3 / r^5 = cos(theta) sin^3(theta) cos(3*phi) / r^5
//                     = z*x*(x^2 - 3*y^2) / r^5
//
// so that on the surface grad_r = -d(psi)/dr = (l+1)*psi = 5*z*x*(x^2 - 3*y^2),
// matching bc_y43 in BoundaryCondsModule.
// ---------------------------------------------------------------------------
static void exact_y43(SimState &state, double rss) {
  const int N = state.n_surface;

  for (int k = 0; k < state.n_radial; ++k) {
    const double r = state.radii[k];
    const double f = radial_factor(4, r, rss); // 1/r^5 when open
    for (int i = 0; i < N; ++i) {
      const double x = state.x[i];
      const double y = state.y[i];
      const double z = state.z[i];
      state.potential[idx3(k, i, N)] = z * x * (x * x - 3.0 * y * y) * f;
    }
  }
}

void ExactPotentialModule::execute(const RunConfig &cfg, SimState &state) {
  const std::string &bc = cfg.boundary_conds;

  // Make sure the field is sized for the 3-D grid even if radial_grid ran
  // before the surface arrays were populated.
  state.potential.assign(
      static_cast<std::size_t>(state.n_radial) * state.n_surface, 0.0);

  const double rss = cfg.source_surface_radius;
  validate_source_surface(rss, state.radii, "exact_potential");

  if (bc == "dipole")
    exact_dipole(state, rss);
  else if (bc == "tilted_dipole")
    exact_tilted_dipole(state, rss);
  else if (bc == "shifted_dipole") {
    // Not a single harmonic about the origin, so there is no closed-form PFSS
    // solution to scale into -- the source surface would have to be satisfied
    // by an infinite image series. Refuse rather than emit a wrong reference.
    if (rss > 0.0)
      throw std::runtime_error(
          "exact_potential: shifted_dipole has no closed-form solution with a "
          "source surface. Use dipole, tilted_dipole or y43 for PFSS "
          "verification.");
    exact_shifted_dipole(state);
  } else if (bc == "y43")
    exact_y43(state, rss);
  else
    throw std::runtime_error("exact_potential only supports dipole / "
                             "tilted_dipole / shifted_dipole / y43, got: \"" +
                             bc + "\"");
}
