#pragma once
#include "modules/base_module.hpp"

// Traces magnetic field lines of B = -grad(Psi) through the exterior r > 1 by
// direct evaluation of the boundary integral's target gradient (greens.hpp):
//
//   B(x) = -1/(4*pi) * sum_j  grad_r[j]  grad_t G(x_j, x)  areas[j]
//
// so it needs only the surface sources (x, y, z, areas, grad_r) -- it runs
// without the potential module, e.g.
//
//   modules latlon_grid boundary_conds fieldline_trace
//
// Lines are integrated with fixed-step RK4 in arc length, both directions
// from each seed, and written as polylines to their own CSV (plus a per-line
// manifest); see the fieldline_* namelist keys in structs.hpp.
class FieldlineModule : public SimModule {
public:
  void execute(const RunConfig &cfg, SimState &state) override;
};
