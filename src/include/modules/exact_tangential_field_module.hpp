#pragma once
#include "modules/base_module.hpp"

// Computes the exact analytic tangential derivatives of the dipole scalar
// potential directly from the closed-form formula on the unit sphere:
//
//   grad_theta = d(psi)/d(theta)
//   grad_phi   = d(psi)/d(phi)
//
// These match the (metric-free) convention of TangentialFieldModule, so the
// analytic result can be compared point-by-point against the finite-difference
// tangential field. Unlike the finite-difference version this module is
// pointwise and therefore grid-agnostic (lat-lon and icosahedral grids).
// Writes the result into state.grad_phi and state.grad_theta.
// Supports boundary_conds: dipole, tilted_dipole, shifted_dipole.
class ExactTangentialFieldModule : public SimModule {
public:
  void execute(const RunConfig &cfg, SimState &state) override;
};
