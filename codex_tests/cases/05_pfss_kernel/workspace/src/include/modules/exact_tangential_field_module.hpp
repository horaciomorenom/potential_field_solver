#pragma once
#include "modules/base_module.hpp"

// Computes all three components of the magnetic field B = -grad(psi) from the
// closed-form analytic solutions, on every shell of the 3-D grid:
//
//   b_r     = B_r     = -d(psi)/dr
//   b_theta = B_theta = -(1/r) d(psi)/d(theta)
//   b_phi   = B_phi   = -(1/(r sin(theta))) d(psi)/d(phi)
//
// Same arrays and same conventions as BFieldModule, so the analytic result is
// the point-by-point ground truth for it -- off the surface as well as on it.
// Being pointwise it is grid-agnostic (lat-lon and icosahedral alike).
//
// (The name is historical: it once supplied only the tangential pair at r = 1.)
// Supports boundary_conds: dipole, tilted_dipole, shifted_dipole, y43.
class ExactTangentialFieldModule : public SimModule {
public:
  void execute(const RunConfig &cfg, SimState &state) override;
};
