# Task: add an optional finite source-surface PFSS kernel

The current Green kernel models an exterior potential that vanishes at
infinity. Add an optional finite source surface `R_ss` at which the tangential
field vanishes. The existing open kernel must remain the default.

For spherical-harmonic degree `l`, the finite-shell radial multiplier is

```text
M_l(r) = [R_ss^(2l+1)/r^(l+1) - r^l]
         / [l + (l+1)*R_ss^(2l+1)].
```

Requirements:

- Add `source_surface_radius`, default `0` for the existing open kernel, and
  parse it from namelists.
- Preserve the closed-form singular open kernel. Add a smooth Legendre-series
  correction equal to the PFSS multiplier minus the open multiplier, rather
  than replacing the full-resolution boundary data with a truncated harmonic
  expansion.
- Truncate only that smooth, geometrically convergent correction at roughly
  machine precision. Evaluate coefficients and radial derivatives with bounded
  recurrences that do not overflow at large degree.
- Supply consistent scalar-kernel and target-gradient behavior. The scalar
  singularity-subtraction moment becomes
  `4*pi*(1/r - 1/R_ss)`; the vector moment is unchanged.
- Propagate the option through potential evaluation, direct `b_field`
  evaluation, exact harmonic solutions, radial-grid validation, and field-line
  escape logic.
- Enforce `R_ss>1` when enabled and `r_max<=R_ss`.
- Extend aligned dipole, tilted dipole, and Y43 exact solutions with their PFSS
  radial and tangential scalings. Reject shifted-dipole exact PFSS output because
  it is not a single harmonic about the origin.
- At `r=R_ss`, potential and tangential field must vanish while the radial field
  may remain nonzero.
- A very large source-surface radius must approach the existing open solution,
  and omitted/zero configuration must preserve existing behavior.
- Add a small runnable PFSS namelist and concise mathematical documentation.

Validate with analytic dipole or Y43 cases, invalid configurations, the outer
boundary condition, interior numerical-versus-exact agreement, and the large
`R_ss` open-limit check. Do not use a private magnetogram.

