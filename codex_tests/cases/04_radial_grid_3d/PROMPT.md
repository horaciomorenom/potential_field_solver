# Task: extend surface evaluation to a 3-D radial grid

Extend the unit-sphere boundary-integral solver so the source quadrature stays
on `r=1` while targets may occupy a uniform, node-centered stack of spherical
shells.

Requirements:

- Add configuration keys `n_radial` (default 1), `r_max` (default 1), and
  `radial_grid_type` (initially `uniform`). Parse them through `RunConfig`.
- Add a `radial_grid` pipeline module and register/build it. For `n_radial>1`,
  create radii `r_k = 1 + k*(r_max-1)/(n_radial-1)` and a shell-major target-
  field layout. Cartesian target coordinates may be formed on demand as
  `r_k*(x_i,y_i,z_i)`. Shell 0 must exactly reproduce the surface coordinates.
- Keep surface sources (`areas` and prescribed `grad_r`) distinct from radial
  targets. Provide one explicit shell-major indexing helper rather than
  duplicating index arithmetic.
- Generalize potential and exact-potential storage to all target shells.
- Use the stable off-surface exterior Neumann kernel
  `G = 2/R + log((R + r_t - 1)/(R + r_t + 1))`, where `R` is source-target
  distance and sources remain on the unit sphere. Coincident shell-0 targets
  must use the established analytic self term and never produce NaN.
- Extend each existing exact solution with its correct radial decay. A degree
  `l` exterior harmonic decays as `r^(-(l+1))`; shifted dipole must be evaluated
  from its displaced geometry rather than assigned a single harmonic degree.
- For multiple shells, write one CSV per shell plus a manifest containing shell
  index, radius, and file. Preserve the legacy single CSV when `n_radial=1`.
- Validate inconsistent radial configurations with clear errors.
- Add small matched numerical and exact namelists demonstrating the feature and
  document the new pipeline behavior.

Acceptance checks emphasize shell layout, radii, finite aligned-ray evaluation,
analytic radial scaling, numerical agreement off the surface, and backward
compatibility of the one-shell workflow. No plotting or binary document is
required.
