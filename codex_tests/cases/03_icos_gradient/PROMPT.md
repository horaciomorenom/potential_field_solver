# Task: tangential reconstruction on an icosahedral grid

The existing `tangential_field` module supports structured latitude-longitude
grids only. The icosahedral grid already populates `state.neighbors`; use that
adjacency to reconstruct the two tangential derivatives at every vertex.

Requirements:

- Preserve existing results for `uniform` and `uniform_cos_theta` grids.
- Dispatch to a new icosahedral path when `grid_type` is `icosahedral`.
- At each vertex, construct a local orthonormal `(e_theta, e_phi)` tangent basis
  from its Cartesian unit vector. Use a deterministic, finite basis convention
  at a pole where longitude is undefined.
- For every adjacent vertex, project the Cartesian chord into that basis and
  fit `potential[j]-potential[i]` with a two-variable least-squares model.
- Solve the resulting symmetric 2-by-2 normal equations for `grad_theta` and
  `grad_phi`.
- In this historical snapshot these arrays store `+grad_S(psi)`, not
  `B=-grad(psi)`. In particular, `grad_phi` is the orthonormal component
  `(1/sin(theta))*partial(psi)/partial(phi)`, not the raw angular derivative.
  Do not introduce the later sign convention.
- Reject missing or undersized adjacency with a clear error.
- If a local stencil is degenerate, leave its components finite (zero is an
  acceptable guarded result) rather than dividing by a near-zero determinant.
- Reject unknown grid types and keep empty-state behavior safe.

Build the full project. Validate with synthetic tangent-plane data whose exact
two components are known, a degenerate stencil, missing adjacency, and a
structured-grid regression.
