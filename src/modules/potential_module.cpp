#include "modules/potential_module.hpp"
#include <cmath>

void PotentialModule::execute(const RunConfig& cfg, SimState& state) {
    // Placeholder: evaluate phi(x) = sin(x) on each grid point.
    // In a real solver this is where you'd apply a Green's function sum,
    // iterative solver, or FMM-accelerated interaction loop.
    for (int i = 0; i < state.point_count; ++i) {
        state.potential[i] = std::sin(state.x[i]);
    }
    state.solve_residual = 0.0; // set by real solver
}
