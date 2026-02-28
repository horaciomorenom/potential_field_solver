#pragma once
#include "modules/base_module.hpp"

// Initializes the computational grid (x, y coordinates).
class LatLonGridModule : public SimModule {
public:
    void execute(const RunConfig& cfg, SimState& state) override;
};
