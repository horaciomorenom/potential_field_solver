#include "modules/grid_module.hpp"
#include <cmath>
#include <stdexcept>

void GridModule::execute(const RunConfig& cfg, SimState& state) {
    int N = cfg.point_count;
    state.point_count = N;
    state.x.resize(N);
    state.y.assign(N, 0.0);
    state.z.assign(N, 0.0);
    state.areas.assign(N, 2.0 * M_PI / N); // uniform spacing => equal weights
    state.potential.assign(N, 0.0);
    state.grad_r.assign(N, 0.0);
    state.grad_phi.assign(N, 0.0);
    state.grad_theta.assign(N, 0.0);

    if (cfg.grid_type == "uniform") {
        // 1D uniform grid on [0, 2*pi]
        double dx = 2.0 * M_PI / N;
        for (int i = 0; i < N; ++i) {
            state.x[i] = i * dx;
            state.y[i] = 0.0;
        }
    } else {
        throw std::runtime_error("Unknown grid_type: " + cfg.grid_type);
    }
}
