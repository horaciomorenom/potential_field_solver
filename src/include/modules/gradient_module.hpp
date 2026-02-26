#pragma once
#include "modules/base_module.hpp"

// Computes grad(phi) via finite differences on the potential field.
class GradientModule : public SimModule {
public:
    void execute(const RunConfig& cfg, SimState& state) override;
};
