#pragma once
#include "modules/base_module.hpp"

// Writes SimState fields to a CSV file.
class OutputModule : public SimModule {
public:
    void execute(const RunConfig& cfg, SimState& state) override;
};
