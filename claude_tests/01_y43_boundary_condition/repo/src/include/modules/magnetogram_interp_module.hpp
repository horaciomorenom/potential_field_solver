#pragma once
#include "modules/base_module.hpp"

// Reads a gzipped FITS magnetogram and interpolates B_r onto an existing grid.
// Requires the grid to be set up first (e.g. by icos_grid or latlon_grid).
//
// Supported interp_method values (set in namelist):
//   "bilinear"      – bilinear interpolation in (phi, cos_theta) space
//   "conservative"  – first-order area-weighted conservative remapping
class MagnetogramInterpModule : public SimModule {
public:
    void execute(const RunConfig& cfg, SimState& state) override;
};
