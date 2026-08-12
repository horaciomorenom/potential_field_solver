#pragma once
#include "modules/base_module.hpp"

// Computes tangential magnetic field components (grad_phi and grad_theta)
// from the scalar potential via B = -grad(psi), so grad_theta = B_theta =
// -d(psi)/d(theta) and grad_phi = B_phi = -(1/sin(theta)) d(psi)/d(phi).
// Dispatches on cfg.grid_type:
//   - lat-lon grids ("uniform", "uniform_cos_theta"): centered finite
//     differences in theta/phi.
//   - icosahedral grid ("icosahedral"): per-point least-squares gradient fit
//     using the adjacency list in state.neighbors.
class TangentialFieldModule : public SimModule {
public:
    void execute(const RunConfig &cfg, SimState &state) override;
};