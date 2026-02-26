#include "modules/gradient_module.hpp"

void GradientModule::execute(const RunConfig& cfg, SimState& state) {
    int N = state.point_count;
    if (N < 2) return;

    double dx = state.x[1] - state.x[0];

    // Central differences (periodic wrap-around)
    for (int i = 0; i < N; ++i) {
        int im = (i - 1 + N) % N;
        int ip = (i + 1) % N;
        state.grad_r[i]     = (state.potential[ip] - state.potential[im]) / (2.0 * dx);
        state.grad_phi[i]   = 0.0;
        state.grad_theta[i] = 0.0;
    }
}
