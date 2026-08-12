#include "modules/latlon_grid_module.hpp"
#include <cmath>
#include <stdexcept>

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
//                         area weight = d(cos θ) · dφ  (identical for all cells)
// ---------------------------------------------------------------------------
void LatLonGridModule::execute(const RunConfig& cfg, SimState& state) {
    // Derive grid dimensions: Nphi = 2*Ntheta, total ≈ cfg.point_count
    const int Ntheta = std::max(1, static_cast<int>(std::round(
                                   std::sqrt(cfg.point_count / 2.0))));
    const int Nphi   = 2 * Ntheta;
    const int N      = Ntheta * Nphi;

    state.point_count = N;
    state.x.resize(N);
    state.y.resize(N);
    state.z.resize(N);
    state.areas.resize(N);
    state.potential.assign(N, 0.0);
    state.grad_r.assign(N, 0.0);
    state.grad_phi.assign(N, 0.0);
    state.grad_theta.assign(N, 0.0);

    const double dtheta = M_PI         / Ntheta;
    const double dphi   = 2.0 * M_PI  / Nphi;

    if (cfg.grid_type == "uniform") {
        // ----------------------------------------------------------------
        // Uniform in theta: theta_i = (i+0.5)*dtheta,  phi_j = j*dphi
        // dA = sin(theta_i) * dtheta * dphi
        // ----------------------------------------------------------------
        for (int i = 0; i < Ntheta; ++i) {
            const double theta  = (i + 0.5) * dtheta;
            const double stheta = std::sin(theta);
            const double ctheta = std::cos(theta);
            const double area   = stheta * dtheta * dphi;

            for (int j = 0; j < Nphi; ++j) {
                const double phi = j * dphi;
                const int    idx = i * Nphi + j;

                state.x[idx]     = stheta * std::cos(phi);
                state.y[idx]     = stheta * std::sin(phi);
                state.z[idx]     = ctheta;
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
        const double area  = d_cos * dphi;

        for (int i = 0; i < Ntheta; ++i) {
            const double cos_theta = 1.0 - (i + 0.5) * d_cos;
            const double sin_theta = std::sqrt(std::max(0.0, 1.0 - cos_theta * cos_theta));

            for (int j = 0; j < Nphi; ++j) {
                const double phi = j * dphi;
                const int    idx = i * Nphi + j;

                state.x[idx]     = sin_theta * std::cos(phi);
                state.y[idx]     = sin_theta * std::sin(phi);
                state.z[idx]     = cos_theta;
                state.areas[idx] = area;
            }
        }
    } else {
        throw std::runtime_error("LatLonGridModule: unknown grid_type: " + cfg.grid_type);
    }
}
