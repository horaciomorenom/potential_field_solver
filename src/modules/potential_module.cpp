#include "modules/potential_module.hpp"
#include <cmath>

// ---------------------------------------------------------------------------
// Green's function kernel G(x', x).
// Replace this body with the actual kernel (e.g. 1/|x'-x| for Laplace).
// x' = source point (xs, ys, zs), x = target point (xt, yt, zt).
// ---------------------------------------------------------------------------
static double green_function(double xs, double ys, double zs,
                             double xt, double yt, double zt)
{
    const double r = std::sqrt((xs - xt) * (xs - xt) + 
                               (ys - yt) * (ys - yt) +  
                               (zs - zt) * (zs - zt));
    
    // vector radii
    const double rs = std::sqrt(xs*xs + ys*ys + zs*zs);
    const double rt = std::sqrt(xt*xt + yt*yt + zt*zt);
    
    // cos(gamma) angle between r_s and r_t
    const double cos_gamma = (1 / (rs * rt)) * (xs*xt + ys*yt + zs*zt);

    //return 1.0;
    return (2 / r) - (std::log(1 + r - rt * cos_gamma) - std::log((1 - cos_gamma) * rs));
}

// ---------------------------------------------------------------------------
// Evaluate the boundary integral at every grid vertex:
//
//   Psi(x_i) = 1/(4*pi) * sum_j  grad_r[j] * G(x_j, x_i) * areas[j]
//
// This is a direct O(N^2) quadrature sum.
// ---------------------------------------------------------------------------
void PotentialModule::execute(const RunConfig& cfg, SimState& state) {
    const int    N      = state.point_count;
    const double inv4pi = 1.0 / (4.0 * M_PI);

    for (int i = 0; i < N; ++i) {
        double sum = 0.0;
        for (int j = 0; j < N; ++j) {
            if (i == j) continue;

            sum += state.grad_r[j]
                   * green_function(state.x[j], state.y[j], state.z[j],
                                    state.x[i], state.y[i], state.z[i])
                   * state.areas[j];
        }
        state.potential[i] = inv4pi * sum;
    }

    state.solve_residual = 0.0;
}
