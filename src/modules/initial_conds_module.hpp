#pragma once
#include "modules/base_module.hpp"

// Fills state.grad_r with an analytic initial condition chosen by
// cfg.initial_conds.  Supported types: dipole, tilted_dipole, uniform,
// gaussian, sh43, rh4.
class InitialCondsModule : public SimModule {
public:
    void execute(const RunConfig& cfg, SimState& state) override;
};
