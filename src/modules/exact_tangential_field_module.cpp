#include "modules/exact_tangential_field_module.hpp"
#include "greens.hpp"
#include "grid3d.hpp"
#include "pfss_validation.hpp"
#include <cmath>
#include <stdexcept>

// ---------------------------------------------------------------------------
// Analytic magnetic field B = -grad(psi) of the exact exterior solutions,
// evaluated on every shell of the 3-D grid. This is the ground-truth reference
// the b_field module is measured against, so it fills the same arrays with the
// same conventions: b_r / b_theta / b_phi, indexed via idx3.
//
//   B_r     = -d(psi)/dr
//   B_theta = -(1/r) d(psi)/d(theta)
//   B_phi   = -(1/(r sin(theta))) d(psi)/d(phi)
//
// The 1/r and 1/(r sin(theta)) metric factors make these the physical field
// components. On the unit sphere the 1/r drops out, which is why the previous
// surface-only version of this module could omit it.
//
// RADIAL SCALING. A degree-l harmonic decays as psi = Y_l(theta, phi)/r^(l+1),
// so differentiating in any of the three directions produces the SAME extra
// power of r:
//
//   B_r     = (l+1) Y_l / r^(l+2)
//   B_theta = -(1/r) (d Y_l/d theta) / r^(l+1)          = B_theta(1) / r^(l+2)
//   B_phi   = -(1/(r sin theta)) (d Y_l/d phi) / r^(l+1) = B_phi(1) / r^(l+2)
//
// i.e. every component is its surface value divided by r^(l+2). So each case
// below computes the r = 1 expressions once and applies a single scalar factor,
// which is 1/r^3 for the l = 1 dipoles and 1/r^6 for l = 4 (y43). With a single
// shell at r = 1 (the default) this reduces exactly to the previous
// surface-only formulas.
//
// shifted_dipole is the exception: it is not a single harmonic about the
// origin, so it is evaluated from the physical target coordinates and projected
// onto the tangent basis at the target direction, as exact_potential does.
//
// On the unit sphere: x = sin(theta) cos(phi), y = sin(theta) sin(phi),
//                     z = cos(theta), so theta = acos(z), phi = atan2(y, x).
// ---------------------------------------------------------------------------

namespace {

// Surface (r = 1) components of one point, later scaled by the radial factors
// of a degree-l harmonic.
struct Bsurf {
  double br, bt, bp;
};

// Fill every shell from a callable giving the r = 1 components at a surface
// point, applying the radial scaling of a degree-l harmonic.
//
// For the open kernel all three components share the single factor 1/r^(l+2).
// A source surface splits them, because psi = (l+1) M_l(r) Y_l gives
//
//   B_r   = -(l+1) M_l'(r) Y_l          -> factor -M_l'(r)      * surface value
//   B_tan = -(l+1) M_l(r)/r * grad_S Y  -> factor (l+1)M_l(r)/r * surface value
//
// Both reduce to r^-(l+2) as R_ss -> infinity, so the open path is unchanged.
// The split is the whole point: it is what drives B_tan to zero at r = R_ss
// (M_l(R_ss) = 0) while B_r stays finite there.
template <typename F>
void fill_scaled(SimState &state, int l, double rss, F surface_value) {
  const int N = state.n_surface;
  for (int k = 0; k < state.n_radial; ++k) {
    const double r = state.radii[k];
    // The open path keeps the historical single-factor expression verbatim, so
    // that runs without a source surface stay bit-for-bit reproducible.
    double f_r, f_tan;
    if (rss <= 0.0) {
      f_r = f_tan = std::pow(r, -(l + 2));
    } else {
      double M, dM;
      ss_multiplier(l, r, rss, M, dM);
      f_r = -dM;
      f_tan = (l + 1) * M / r;
    }
    for (int i = 0; i < N; ++i) {
      const Bsurf b = surface_value(i);
      const std::size_t t = idx3(k, i, N);
      state.b_r[t] = f_r * b.br;
      state.b_theta[t] = f_tan * b.bt;
      state.b_phi[t] = f_tan * b.bp;
    }
  }
}

// Spherical basis at a unit direction, with the conventional phi = 0 fallback
// at the poles where the azimuth is undefined.
struct Basis {
  double cos_t, sin_t, cos_p, sin_p;
};

Basis basis_at(const SimState &state, int i) {
  const double z = state.z[i];
  const double sin_t = std::sqrt(std::max(0.0, 1.0 - z * z));
  return {z, sin_t, (sin_t > 0.0) ? state.x[i] / sin_t : 1.0,
          (sin_t > 0.0) ? state.y[i] / sin_t : 0.0};
}

// ---------------------------------------------------------------------------
// z-aligned dipole (l = 1):  psi = cos(theta)/r^2
//   B_r     = 2 cos(theta)
//   B_theta = sin(theta)
//   B_phi   = 0                                        (all at r = 1)
// ---------------------------------------------------------------------------
void exact_dipole(SimState &state, double rss) {
  fill_scaled(state, 1, rss, [&state](int i) {
    const double z = state.z[i];
    return Bsurf{2.0 * z, std::sqrt(std::max(0.0, 1.0 - z * z)), 0.0};
  });
}

// ---------------------------------------------------------------------------
// Tilted dipole (alpha = 45 deg from +z toward +x), l = 1:
//   psi = (sin(alpha) x + cos(alpha) z)/r^2, so at r = 1 the surface value of
//   psi is m_hat . r_hat and
//   B_r     = 2 (sin(alpha) sin(theta) cos(phi) + cos(alpha) cos(theta))
//   B_theta = cos(alpha) sin(theta) - sin(alpha) cos(theta) cos(phi)
//   B_phi   = sin(alpha) sin(phi)
// ---------------------------------------------------------------------------
void exact_tilted_dipole(SimState &state, double rss,
                         double tilt_deg = 45.0) {
  const double tilt = tilt_deg * M_PI / 180.0;
  const double ca = std::cos(tilt);
  const double sa = std::sin(tilt);
  fill_scaled(state, 1, rss, [&state, ca, sa](int i) {
    const Basis b = basis_at(state, i);
    return Bsurf{2.0 * (sa * state.x[i] + ca * state.z[i]),
                 ca * b.sin_t - sa * b.cos_t * b.cos_p, sa * b.sin_p};
  });
}

// ---------------------------------------------------------------------------
// Real spherical harmonic Y_4^3 (unnormalised), l = 4:
//   psi = cos(theta) sin^3(theta) cos(3 phi) / r^5
//   B_r     = 5 cos(theta) sin^3(theta) cos(3 phi)
//   B_theta = sin^2(theta) (sin^2(theta) - 3 cos^2(theta)) cos(3 phi)
//   B_phi   = 3 cos(theta) sin^2(theta) sin(3 phi)
//
// Every component carries a sin^2(theta) factor, so they vanish smoothly at the
// poles and the 1/sin(theta) metric factor never blows up.
// ---------------------------------------------------------------------------
void exact_y43(SimState &state, double rss) {
  fill_scaled(state, 4, rss, [&state](int i) {
    const Basis b = basis_at(state, i);
    const double sin2 = b.sin_t * b.sin_t;
    // triple-angle identities: cos(3p) = cos p (4 cos^2 p - 3),
    //                          sin(3p) = sin p (3 - 4 sin^2 p)
    const double cos_3phi = b.cos_p * (4.0 * b.cos_p * b.cos_p - 3.0);
    const double sin_3phi = b.sin_p * (3.0 - 4.0 * b.sin_p * b.sin_p);
    return Bsurf{5.0 * b.cos_t * sin2 * b.sin_t * cos_3phi,
                 sin2 * (sin2 - 3.0 * b.cos_t * b.cos_t) * cos_3phi,
                 3.0 * b.cos_t * sin2 * sin_3phi};
  });
}

// ---------------------------------------------------------------------------
// Shifted dipole at r0 = (1/2, 0, 0), m = z_hat:
//   psi = z / D^3,  D = |x - r0|,  harmonic everywhere outside r0 but NOT a
//   single harmonic about the origin, so no r^-(l+2) scaling applies: it is
//   evaluated from the physical target coordinates on each shell.
//
// grad(psi) = z_hat/D^3 - 3 z (x - r0)/D^5, and B = -grad(psi), so with e any
// of the three unit vectors at the target,
//
//   B . e = 3 z ((x - r0) . e)/D^5 - (z_hat . e)/D^3
// ---------------------------------------------------------------------------
void exact_shifted_dipole(SimState &state) {
  const double x0 = 0.5;
  const int N = state.n_surface;

  for (int k = 0; k < state.n_radial; ++k) {
    const double r = state.radii[k];
    for (int i = 0; i < N; ++i) {
      const Basis b = basis_at(state, i);

      // Physical target and its offset from the dipole's location.
      const double px = r * state.x[i], py = r * state.y[i],
                   pz = r * state.z[i];
      const double dx = px - x0;
      const double D = std::sqrt(dx * dx + py * py + pz * pz);
      const double D3 = D * D * D;
      const double D5 = D3 * D * D;

      // Unit vectors at the target direction.
      const double er[3] = {state.x[i], state.y[i], state.z[i]};
      const double et[3] = {b.cos_t * b.cos_p, b.cos_t * b.sin_p, -b.sin_t};
      const double ep[3] = {-b.sin_p, b.cos_p, 0.0};

      auto comp = [&](const double e[3]) {
        const double dot = dx * e[0] + py * e[1] + pz * e[2];
        return 3.0 * pz * dot / D5 - e[2] / D3;
      };

      const std::size_t t = idx3(k, i, N);
      state.b_r[t] = comp(er);
      state.b_theta[t] = comp(et);
      state.b_phi[t] = comp(ep);
    }
  }
}

} // namespace

void ExactTangentialFieldModule::execute(const RunConfig &cfg,
                                         SimState &state) {
  if (state.n_surface == 0)
    return;

  const std::size_t n =
      static_cast<std::size_t>(state.n_radial) * state.n_surface;
  state.b_r.assign(n, 0.0);
  state.b_theta.assign(n, 0.0);
  state.b_phi.assign(n, 0.0);

  const std::string &bc = cfg.boundary_conds;

  const double rss = cfg.source_surface_radius;
  validate_source_surface(rss, state.radii, "exact_tangential_field");

  if (bc == "dipole")
    exact_dipole(state, rss);
  else if (bc == "tilted_dipole")
    exact_tilted_dipole(state, rss);
  else if (bc == "shifted_dipole") {
    // See exact_potential: no closed-form PFSS solution for an off-centre
    // dipole, so there is no reference to compare against.
    if (rss > 0.0)
      throw std::runtime_error(
          "exact_tangential_field: shifted_dipole has no closed-form solution "
          "with a source surface. Use dipole, tilted_dipole or y43 for PFSS "
          "verification.");
    exact_shifted_dipole(state);
  } else if (bc == "y43")
    exact_y43(state, rss);
  else
    throw std::runtime_error("exact_tangential_field only supports dipole / "
                             "tilted_dipole / shifted_dipole / y43, got: \"" +
                             bc + "\"");
}
