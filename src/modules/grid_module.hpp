#pragma once
#include "modules/base_module.hpp"

// Initializes the computational grid (x, y coordinates).
class GridModule : public SimModule {
public:
    void execute(const RunConfig& cfg, SimState& state) override;
};
