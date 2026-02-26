#include "modules/initial_conds_module.hpp"
#include <cmath>
#include <algorithm>
#include <stdexcept>

// ---------------------------------------------------------------------------
// Radial component of the magnetic dipole field on the unit sphere (r = 1).
//
// Scalar potential:  psi(r) = (m . r) / (4*pi*r^3)
// Magnetic field:    H = -grad(psi)  =>  H_r = 2*(m . r_hat) / (4*pi*r^3)
//
// With m = |m| z_hat and normalising |m|/(4*pi) = 1:
//   grad_r = B_r = 2 cos(theta) = 2 z
// ---------------------------------------------------------------------------
static void ic_dipole(SimState& state) {
    for (int i = 0; i < state.point_count; ++i)
        state.grad_r[i] = 2.0 * state.z[i];
}

// ---------------------------------------------------------------------------
// Tilted dipole (alpha = 45 deg from +z toward +x).
// m_hat = sin(alpha) x_hat + cos(alpha) z_hat, so:
//   m_hat . r_hat = x*sin(alpha) + z*cos(alpha)
//   grad_r = B_r = 2*(m_hat . r_hat) = 2*(x*sin(alpha) + z*cos(alpha))
// ---------------------------------------------------------------------------
static void ic_tilted_dipole(SimState& state, double tilt_deg = 45.0) {
    const double tilt = tilt_deg * M_PI / 180.0;
    const double ct   = std::cos(tilt);
    const double st   = std::sin(tilt);
    for (int i = 0; i < state.point_count; ++i)
        state.grad_r[i] = 2.0 * (ct * state.z[i] + st * state.x[i]);
}

// ---------------------------------------------------------------------------
// grad_r = 1  everywhere
// ---------------------------------------------------------------------------
static void ic_uniform(SimState& state) {
    for (int i = 0; i < state.point_count; ++i)
        state.grad_r[i] = 1.0;
}

// ---------------------------------------------------------------------------
// grad_r = exp(-alpha * (1 - z))   Gaussian blob centred at the north pole.
// ---------------------------------------------------------------------------
static void ic_gaussian(SimState& state, double alpha = 8.0) {
    for (int i = 0; i < state.point_count; ++i)
        state.grad_r[i] = std::exp(-alpha * (1.0 - state.z[i]));
}

// ---------------------------------------------------------------------------
// Real spherical harmonic Y_4^3 (un-normalised):
//   grad_r = x*(x^2 - 3*y^2)*z
// ---------------------------------------------------------------------------
static void ic_sh43(SimState& state) {
    for (int i = 0; i < state.point_count; ++i) {
        double x = state.x[i], y = state.y[i], z = state.z[i];
        state.grad_r[i] = x * (x*x - 3.0*y*y) * z;
    }
}

// ---------------------------------------------------------------------------
// Rossby-Haurwitz wave 4:
//   grad_r(lat, lon) = (2*pi/7)*sin(lat) + 30*sin(lat)*cos^4(lat)*cos(4*lon)
// lat and lon derived from (x, y, z) on the unit sphere.
// ---------------------------------------------------------------------------
static void ic_rh4(SimState& state) {
    for (int i = 0; i < state.point_count; ++i) {
        double z   = state.z[i];
        double lat = std::asin(std::max(-1.0, std::min(1.0, z)));
        double lon = std::atan2(state.y[i], state.x[i]);
        double cl  = std::cos(lat);
        state.grad_r[i] =
            (2.0 * M_PI / 7.0) * std::sin(lat)
            + 30.0 * std::sin(lat) * cl*cl*cl*cl * std::cos(4.0 * lon);
    }
}

// ---------------------------------------------------------------------------
// Module entry point
// ---------------------------------------------------------------------------
void InitialCondsModule::execute(const RunConfig& cfg, SimState& state) {
    if (state.point_count == 0) return;

    const std::string& ic = cfg.initial_conds;

    if      (ic == "dipole")        ic_dipole(state);
    else if (ic == "tilted_dipole") ic_tilted_dipole(state);
    else if (ic == "uniform")       ic_uniform(state);
    else if (ic == "gaussian")      ic_gaussian(state);
    else if (ic == "sh43")          ic_sh43(state);
    else if (ic == "rh4")           ic_rh4(state);
    else
        throw std::runtime_error("Unknown initial_conditions: \"" + ic + "\"");
}
