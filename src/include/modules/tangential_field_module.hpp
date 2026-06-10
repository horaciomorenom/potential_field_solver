#pragma once
#include "modules/base_module.hpp"

// Computes tangential magnetic field components (grad_phi and grad_theta) 
// from scalar potential using centered finite difference scheme.
// Only works with lat-lon grids - throws error for icosahedral grids.
class TangentialFieldModule : public SimModule {
public:
    void execute(const RunConfig &cfg, SimState &state) override;
};