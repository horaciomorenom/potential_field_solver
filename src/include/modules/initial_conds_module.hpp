#pragma once
#include "modules/base_module.hpp"

// Fills state.grad_r with an analytic initial condition chosen by
// cfg.initial_conds.  Supported types: dipole, tilted_dipole, shifted_dipole,
// y43.
class InitialCondsModule : public SimModule {
public:
  void execute(const RunConfig &cfg, SimState &state) override;
};
