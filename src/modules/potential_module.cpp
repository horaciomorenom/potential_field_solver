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
    // TODO: implement the actual Green's function kernel
    (void)xs; (void)ys; (void)zs;
    (void)xt; (void)yt; (void)zt;
    return 1.0;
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
            sum += state.grad_r[j]
                   * green_function(state.x[j], state.y[j], state.z[j],
                                    state.x[i], state.y[i], state.z[i])
                   * state.areas[j];
        }
        state.potential[i] = inv4pi * sum;
    }

    state.solve_residual = 0.0;
}
