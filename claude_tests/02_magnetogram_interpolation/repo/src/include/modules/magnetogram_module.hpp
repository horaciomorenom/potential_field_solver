#pragma once
#include "modules/base_module.hpp"

// Loads a gzipped FITS magnetogram and sets up a uniform lat-lon grid
// matching the file dimensions.  Combines grid setup + initial conditions
// into a single module, replacing latlon_grid + initial_conds in the pipeline.
class MagnetogramModule : public SimModule {
public:
    void execute(const RunConfig& cfg, SimState& state) override;
};
