#pragma once
#include "modules/base_module.hpp"

// Fills state.grad_r with an analytic boundary condition chosen by
// cfg.boundary_conds.  Supported types: dipole, tilted_dipole, shifted_dipole,
// y43.
class BoundaryCondsModule : public SimModule {
public:
  void execute(const RunConfig &cfg, SimState &state) override;
};
