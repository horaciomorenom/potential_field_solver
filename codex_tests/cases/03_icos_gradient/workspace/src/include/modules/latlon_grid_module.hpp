#pragma once
#include "modules/base_module.hpp"

// Builds a 2-D latitude-longitude grid on the unit sphere, filling x, y, z and
// areas.  Grid dimensions derive from cfg.point_count (Nphi = 2*Ntheta).
// Supported grid_type values:
//   "uniform"           – uniform spacing in colatitude theta
//   "uniform_cos_theta" – uniform spacing in cos(theta) (equal-area)
class LatLonGridModule : public SimModule {
public:
  void execute(const RunConfig &cfg, SimState &state) override;
};
