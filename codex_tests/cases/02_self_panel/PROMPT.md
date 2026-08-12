# Task: restore the singular self-panel contribution

`PotentialModule` evaluates the boundary integral with a direct quadrature but
currently drops the singular term `j == i`. Replace that omission with an
analytic equal-area spherical-cap model for the target point's own control
area.

For a panel of area `A`, define

```text
gamma_star = acos(1 - A/(2*pi))
I(A) = 0.5 * [4*sin(gamma_star/2)
       + (1-cos(gamma_star))*(log(sin(gamma_star/2)) - 0.5)]
```

Requirements:

- At `j == i`, accumulate `state.grad_r[i] * I(state.areas[i])`.
- Do not evaluate the point Green kernel at coincidence.
- Do not multiply the analytic `I(A)` by the panel area a second time; it is
  already an integrated contribution.
- Preserve the off-diagonal Green kernel, source-area weighting, the global
  `1/(4*pi)` normalization, OpenMP independence, and `solve_residual` behavior.
- Keep the implementation finite for ordinary positive spherical panel areas.
- Document the replacement clearly in the source.

Build the complete project and validate the module on one-point and two-point
states where the expected self and off-diagonal contributions can be computed
independently.

