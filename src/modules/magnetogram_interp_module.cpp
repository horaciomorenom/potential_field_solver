#include "modules/magnetogram_interp_module.hpp"
#include "fits_utils.hpp"
#include <cmath>
#include <stdexcept>

// ---------------------------------------------------------------------------
// Bilinear interpolation in (phi, cos_theta) space.
//
// The source grid (CEA magnetogram) is uniform in these coordinates:
//   phi_j   = (j + 0.5) * dphi,   j = 0 .. Nphi-1
//   cos_th_i = -1 + (i + 0.5) * d_cos,  i = 0 .. Ntheta-1  (south-to-north)
//
// For a target point (x, y, z) we compute (phi, cos_theta), map to
// fractional source indices, and bilinearly interpolate the 4 neighbours.
// Wraps in phi (periodic); clamps in cos_theta.
// ---------------------------------------------------------------------------
static void interp_bilinear(const FitsImage& img, SimState& state) {
    const int Nphi   = img.Nphi;
    const int Ntheta = img.Ntheta;
    const double dphi  = 2.0 * M_PI / Nphi;
    const double d_cos = 2.0 / Ntheta;

    for (int p = 0; p < state.point_count; ++p) {
        // Target point spherical coordinates
        double phi = std::atan2(state.y[p], state.x[p]);
        if (phi < 0.0) phi += 2.0 * M_PI;
        const double cos_theta = state.z[p];
        // sin(lat) = cos(theta), CEA rows are uniform in sin(lat)
        const double sin_lat = cos_theta;

        // Fractional source indices (cell-centred)
        double fj = phi / dphi - 0.5;
        double fi = (sin_lat + 1.0) / d_cos - 0.5;

        // Clamp latitude index
        fi = std::max(0.0, std::min(fi, static_cast<double>(Ntheta - 1)));

        int i0 = static_cast<int>(std::floor(fi));
        int i1 = i0 + 1;
        double wi = fi - i0;

        // Clamp row indices
        i0 = std::max(0, std::min(i0, Ntheta - 1));
        i1 = std::max(0, std::min(i1, Ntheta - 1));

        // Wrap longitude index (periodic)
        int j0 = static_cast<int>(std::floor(fj));
        double wj = fj - j0;
        j0 = ((j0 % Nphi) + Nphi) % Nphi;
        int j1 = (j0 + 1) % Nphi;

        // Bilinear interpolation
        double v00 = img.pixels[i0 * Nphi + j0];
        double v01 = img.pixels[i0 * Nphi + j1];
        double v10 = img.pixels[i1 * Nphi + j0];
        double v11 = img.pixels[i1 * Nphi + j1];

        state.grad_r[p] = (1 - wi) * ((1 - wj) * v00 + wj * v01)
                         +      wi * ((1 - wj) * v10 + wj * v11);
    }
}

// ---------------------------------------------------------------------------
// First-order conservative (area-weighted) remapping.
//
// For each source pixel, find the nearest target vertex and accumulate
// flux weighted by the source cell area.  Then divide by the target cell area
// to get the area-averaged field value.
//
// This preserves the total signed flux: sum(B_r * A) is identical on both
// grids (up to floating-point rounding).
//
// The source cell area for a CEA grid is constant: A_src = d_cos * dphi.
// ---------------------------------------------------------------------------
static void interp_conservative(const FitsImage& img, SimState& state) {
    const int Nphi   = img.Nphi;
    const int Ntheta = img.Ntheta;
    const double dphi  = 2.0 * M_PI / Nphi;
    const double d_cos = 2.0 / Ntheta;
    const double A_src = d_cos * dphi;

    const int N = state.point_count;

    // Accumulate flux into each target cell
    std::vector<double> flux(N, 0.0);

    for (int i = 0; i < Ntheta; ++i) {
        // Source pixel centre in Cartesian (on the unit sphere)
        const double sin_lat   = -1.0 + (i + 0.5) * d_cos;
        const double cos_theta = sin_lat;  // sin(lat) = cos(colatitude)
        const double sin_theta = std::sqrt(std::max(0.0, 1.0 - cos_theta * cos_theta));

        for (int j = 0; j < Nphi; ++j) {
            const double phi_src = (j + 0.5) * dphi;
            const double sx = sin_theta * std::cos(phi_src);
            const double sy = sin_theta * std::sin(phi_src);
            const double sz = cos_theta;

            // Find nearest target vertex (brute force; fine for typical sizes)
            int nearest = 0;
            double best_dot = -2.0;
            for (int k = 0; k < N; ++k) {
                double dot = sx * state.x[k] + sy * state.y[k] + sz * state.z[k];
                if (dot > best_dot) {
                    best_dot = dot;
                    nearest = k;
                }
            }

            flux[nearest] += img.pixels[i * Nphi + j] * A_src;
        }
    }

    // Convert accumulated flux to area-averaged field
    for (int k = 0; k < N; ++k) {
        state.grad_r[k] = (state.areas[k] > 0.0) ? flux[k] / state.areas[k] : 0.0;
    }
}

// ---------------------------------------------------------------------------
// Module entry point
// ---------------------------------------------------------------------------
void MagnetogramInterpModule::execute(const RunConfig& cfg, SimState& state) {
    if (cfg.magnetogram_file.empty())
        throw std::runtime_error("MagnetogramInterpModule: magnetogram_file not set");
    if (state.point_count == 0)
        throw std::runtime_error("MagnetogramInterpModule: grid not initialised");

    auto img = read_fits_gz(cfg.magnetogram_file);

    const std::string& method = cfg.interp_method;
    if (method == "bilinear" || method.empty()) {
        interp_bilinear(img, state);
    } else if (method == "conservative") {
        interp_conservative(img, state);
    } else {
        throw std::runtime_error(
            "MagnetogramInterpModule: unknown interp_method: " + method);
    }
}
