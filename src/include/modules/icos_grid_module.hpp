#pragma once
#include "modules/base_module.hpp"

// Generates an icosahedral grid on the unit sphere via recursive refinement.
// Set icos_levels in namelist.txt; point count = 10*4^(levels-1) + 2.
//   levels=1 ->   12 points
//   levels=2 ->   42 points
//   levels=3 ->  162 points
//   levels=4 ->  642 points
//   levels=5 -> 2562 points
class IcosGridModule : public SimModule {
public:
    void execute(const RunConfig& cfg, SimState& state) override;
};
