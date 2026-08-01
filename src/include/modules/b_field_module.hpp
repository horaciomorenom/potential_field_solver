#pragma once
#include "modules/base_module.hpp"

// Computes all three components of the magnetic field B = -grad(psi) at every
// target of the 3-D grid, directly from the boundary integral with the kernel
// differentiated with respect to the target (eval_B in field_eval.hpp):
//
//   B(x) = -1/(4*pi) sum_j grad_r[j] grad_t G(x_j, x) areas[j]
//
// Fills state.b_r / b_theta / b_phi (3-D, indexed via idx3). It needs only the
// surface sources x, y, z, areas and grad_r, so it REPLACES rather than follows
// the scalar potential solve: a pipeline
//
//   <grid> boundary_conds b_field output
//
// produces the radial and tangential fields with no `potential` module at all.
//
// Unlike the finite-difference module it supersedes, this is grid-agnostic --
// no dependence on row spacing or on an adjacency list, so it works on every
// grid type including gauss_legendre.
class BFieldModule : public SimModule {
public:
  void execute(const RunConfig &cfg, SimState &state) override;
};
