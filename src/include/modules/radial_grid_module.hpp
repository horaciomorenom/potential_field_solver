#pragma once
#include "modules/base_module.hpp"

// Builds the radial grid of spherical shells and resizes the 3-D field arrays.
// Must run AFTER a surface grid module (latlon_grid / icos_grid / magnetogram),
// which sets point_count and sizes the surface arrays.
//
// Nodes are placed on the surface, and `radial_grid_type` picks the spacing:
//
//   uniform (default)  r_k = 1 + k*dr,     dr   = (r_max-1)/(n_radial-1)
//   log                r_k = exp(k*drho),  drho = log(r_max)/(n_radial-1)
//
// Either way shell 0 sits exactly at r = 1 and reproduces the surface-only
// solution. The log grid matches the mesh finite-difference PFSS codes use
// (pfsspy meshes in log r), so their nodes and these shells can be made to
// coincide exactly.
class RadialGridModule : public SimModule {
public:
  void execute(const RunConfig &cfg, SimState &state) override;
};
