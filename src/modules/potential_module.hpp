#pragma once
#include "modules/base_module.hpp"

// Computes the potential field phi(x) = sin(x) as a placeholder kernel.
// Replace with your actual Green's function / solver.
class PotentialModule : public SimModule {
public:
    void execute(const RunConfig& cfg, SimState& state) override;
};
