#pragma once
#include "modules/base_module.hpp"

// Computes the exact analytic scalar potential of the magnetic dipole
// directly from the formula
//
//   psi(r) = (m . r) / (4*pi*r^3)
//
// evaluated on the unit sphere (r = 1) with |m|/(4*pi) = 1.
// Writes the result into state.potential.
// Supports boundary_conds: dipole, tilted_dipole, shifted_dipole.
class ExactPotentialModule : public SimModule {
public:
  void execute(const RunConfig &cfg, SimState &state) override;
};
