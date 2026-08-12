#pragma once
#include "modules/base_module.hpp"

// Builds the uniform radial grid of spherical shells and resizes the 3-D field
// arrays. Must run AFTER a surface grid module (latlon_grid / icos_grid), which
// sets point_count and sizes the surface arrays.
//
// Nodes are placed on the surface: r_k = 1 + k*dr with dr = (r_max-1)/(n_radial-1),
// so shell 0 sits exactly at r = 1 and reproduces the surface-only solution.
class RadialGridModule : public SimModule {
public:
  void execute(const RunConfig &cfg, SimState &state) override;
};
