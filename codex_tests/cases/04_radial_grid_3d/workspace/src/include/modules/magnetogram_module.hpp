#pragma once
#include "modules/base_module.hpp"

// Loads a gzipped FITS magnetogram and sets up an equal-area
// (uniform_cos_theta) grid matching the file dimensions, copying each pixel
// directly into grad_r.  Combines grid setup + boundary conditions into a single
// module, replacing latlon_grid + boundary_conds in the pipeline.
class MagnetogramModule : public SimModule {
public:
  void execute(const RunConfig &cfg, SimState &state) override;
};
