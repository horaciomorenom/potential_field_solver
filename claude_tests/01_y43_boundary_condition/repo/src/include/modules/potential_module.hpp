#pragma once
#include "modules/base_module.hpp"

// Evaluates the boundary integral
//
//   Psi(x) = 1/(4*pi) * integral_S  (d Psi / dn)(x')  G(x', x)  dS
//
// via a direct O(N^2) quadrature sum over the icosahedral grid vertices.
// The normal derivative d Psi / dn is taken from state.grad_r.
// Replace green_function() in the .cpp with the actual kernel.
class PotentialModule : public SimModule {
public:
    void execute(const RunConfig& cfg, SimState& state) override;
};
