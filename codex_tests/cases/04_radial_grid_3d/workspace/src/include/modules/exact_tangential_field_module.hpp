#pragma once
#include "modules/base_module.hpp"

// Computes the exact analytic tangential components of the magnetic field
// B = -grad(psi) directly from the closed-form formula on the unit sphere:
//
//   grad_theta = B_theta = -d(psi)/d(theta)
//   grad_phi   = B_phi   = -(1/sin(theta)) d(psi)/d(phi)
//
// These match the convention of TangentialFieldModule, so the analytic result
// can be compared point-by-point against the finite-difference tangential
// field. Unlike the finite-difference version this module is pointwise and
// therefore grid-agnostic (lat-lon and icosahedral grids).
// Writes the result into state.grad_phi and state.grad_theta.
// Supports boundary_conds: dipole, tilted_dipole, shifted_dipole, y43.
class ExactTangentialFieldModule : public SimModule {
public:
  void execute(const RunConfig &cfg, SimState &state) override;
};
