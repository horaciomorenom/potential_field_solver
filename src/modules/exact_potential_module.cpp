#include "modules/exact_potential_module.hpp"
#include <cmath>
#include <stdexcept>

// ---------------------------------------------------------------------------
// Scalar potential of a z-aligned magnetic dipole on the unit sphere.
//
//   psi(r) = (m . r) / (4*pi*r^3)
//
// With m = |m| z_hat, r = 1, and |m|/(4*pi) = 1:
//   psi = cos(theta) = z
// ---------------------------------------------------------------------------
static void exact_dipole(SimState& state) {
    for (int i = 0; i < state.point_count; ++i)
        state.potential[i] = state.z[i];
}

// ---------------------------------------------------------------------------
// Scalar potential of a tilted dipole (alpha = 45 deg from +z toward +x).
// m_hat = sin(alpha) x_hat + cos(alpha) z_hat, so:
//   psi = m_hat . r_hat = x*sin(alpha) + z*cos(alpha)
// ---------------------------------------------------------------------------
static void exact_tilted_dipole(SimState& state, double tilt_deg = 45.0) {
    const double tilt = tilt_deg * M_PI / 180.0;
    const double ct   = std::cos(tilt);
    const double st   = std::sin(tilt);
    for (int i = 0; i < state.point_count; ++i)
        state.potential[i] = st * state.x[i] + ct * state.z[i];
}

// ---------------------------------------------------------------------------
// Scalar potential of a shifted dipole at r0 = (1/2, 0, 0), m = z_hat.
//
//   psi(r) = z / D^3,  D = |r - r0| = sqrt((x-1/2)^2 + y^2 + z^2)
// ---------------------------------------------------------------------------
static void exact_shifted_dipole(SimState& state) {
    const double x0 = 0.5;
    for (int i = 0; i < state.point_count; ++i) {
        const double dx = state.x[i] - x0;
        const double y  = state.y[i];
        const double z  = state.z[i];
        const double D  = std::sqrt(dx*dx + y*y + z*z);
        state.potential[i] = z / (D * D * D);
    }
}

void ExactPotentialModule::execute(const RunConfig& cfg, SimState& state) {
    const std::string& ic = cfg.initial_conds;

    if      (ic == "dipole")         exact_dipole(state);
    else if (ic == "tilted_dipole")  exact_tilted_dipole(state);
    else if (ic == "shifted_dipole") exact_shifted_dipole(state);
    else
        throw std::runtime_error(
            "exact_potential only supports dipole / tilted_dipole / shifted_dipole, got: \"" + ic + "\"");
}
