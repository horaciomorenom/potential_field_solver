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
// Shifted dipole: source at r0 = (1/2, 0, 0), moment m = z_hat.
//
// Scalar potential:  psi(r) = z / D^3,  D = |r - r0|
// Radial field:      B_r = -d(psi)/dr
//                       = z*(3*x*dx + 3*y^2 - D^2 + 3*z^2) / D^5
// where dx = x - 1/2.
// ---------------------------------------------------------------------------
static void ic_shifted_dipole(SimState& state) {
    const double x0 = 0.5;
    for (int i = 0; i < state.point_count; ++i) {
        const double x  = state.x[i];
        const double y  = state.y[i];
        const double z  = state.z[i];
        const double dx = x - x0;
        const double D2 = dx*dx + y*y + z*z;
        const double D  = std::sqrt(D2);
        const double D5 = D2 * D2 * D;
        state.grad_r[i] = z * (3.0*x*dx + 3.0*y*y - D2 + 3.0*z*z) / D5;
    }
}

// ---------------------------------------------------------------------------
// Spherical harmonic Y_4^3: l = 4, m = 3.
//
// Real spherical harmonic:  Y_4^3 ∝ P_4^3(cos θ) cos(3φ)
//   P_4^3(cos θ) ∝ cos θ sin³θ
//   sin³θ cos(3φ) = x(x² − 3y²)        (Cartesian on the unit sphere)
//
// Radial field from an internal potential of degree l:
//   B_r = (l+1) Y_l^m  →  B_r = 5 z x (x² − 3y²)
// ---------------------------------------------------------------------------
static void ic_y43(SimState& state) {
    for (int i = 0; i < state.point_count; ++i) {
        const double x = state.x[i];
        const double y = state.y[i];
        const double z = state.z[i];
        state.grad_r[i] = 5.0 * z * x * (x * x - 3.0 * y * y);
    }
}

// ---------------------------------------------------------------------------
// Module entry point
// ---------------------------------------------------------------------------
void InitialCondsModule::execute(const RunConfig& cfg, SimState& state) {
    if (state.point_count == 0) return;

    const std::string& ic = cfg.initial_conds;

    if      (ic == "dipole")         ic_dipole(state);
    else if (ic == "tilted_dipole")  ic_tilted_dipole(state);
    else if (ic == "shifted_dipole") ic_shifted_dipole(state);
    else if (ic == "y43")            ic_y43(state);
    else
        throw std::runtime_error("Unknown initial_conditions: \"" + ic + "\"");
}
