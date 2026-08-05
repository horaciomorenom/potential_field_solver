#include "modules/b_field_module.hpp"
#include "field_eval.hpp"
#include "grid3d.hpp"
#include <cmath>
#include <stdexcept>

// ---------------------------------------------------------------------------
// B = -grad(psi) on the whole 3-D grid, straight from the differentiated
// kernel. The evaluation itself, the near-band singularity subtraction and the
// r = 1 treatment all live in eval_B (field_eval.hpp), shared with the
// field-line tracer; this module is the grid sweep and the projection onto the
// spherical basis.
//
// Why this replaces the old finite-difference tangential_field module:
//
//   * it is grid-agnostic. The FD path hardcoded dtheta = pi/Ntheta, i.e. rows
//     equispaced in theta, so it had to reject gauss_legendre outright and was
//     only approximately right on uniform_cos_theta. Nothing here looks at the
//     grid layout.
//   * it needs no adjacency list, so the icosahedral least-squares gradient fit
//     (and its degenerate-determinant fallback) is gone.
//   * it gives the RADIAL component too, on every shell, and off the surface as
//     well as on it -- the FD path was surface-only and tangential-only.
//   * it does not need the scalar potential, so `potential` can be dropped from
//     the pipeline entirely.
//
// Cost is O(n_radial * N^2), the same shape as the potential solve, at roughly
// 3-4x the per-pair work: three components instead of one and one extra square
// root, but no logarithm.
//
// Parallelisation is over the flattened target index t = idx3(k, i, N), exactly
// as in potential_module: it load-balances better than nesting and maps onto an
// MDRangePolicy over (k, i) in the Kokkos port. Each target writes only its own
// entries, so no atomics are needed.
// ---------------------------------------------------------------------------
void BFieldModule::execute(const RunConfig &cfg, SimState &state) {
  const double rss = cfg.source_surface_radius;

  const int N = state.n_surface;
  if (N <= 0)
    throw std::runtime_error("b_field: no surface points. Run a grid module "
                             "before b_field.");
  if (static_cast<int>(state.z.size()) < N || static_cast<int>(state.areas.size()) < N)
    throw std::runtime_error("b_field: surface geometry is incomplete. Run a "
                             "grid module before b_field.");
  if (static_cast<int>(state.grad_r.size()) < N)
    throw std::runtime_error("b_field: no boundary data in grad_r. Run "
                             "boundary_conds or magnetogram before b_field.");

  const int n_radial = state.n_radial;
  const int n_targets = n_radial * N;

  // Mean surface point spacing, as in potential_module: sets the width of the
  // near-field band in which eval_B applies singularity subtraction.
  const double h = std::sqrt(4.0 * M_PI / N);

  state.b_r.assign(static_cast<std::size_t>(n_targets), 0.0);
  state.b_theta.assign(static_cast<std::size_t>(n_targets), 0.0);
  state.b_phi.assign(static_cast<std::size_t>(n_targets), 0.0);

#pragma omp parallel for schedule(static) default(none)                        \
    shared(N, n_targets, h, rss, state)
  for (int t = 0; t < n_targets; ++t) {
    // Inverse of idx3(k, i, N): the flattening is shell-major.
    const int k = t / N; // shell index
    const int i = t % N; // surface point index

    // state.x/y/z are unit DIRECTIONS; the physical target is r_k times that.
    const double ux = state.x[i], uy = state.y[i], uz = state.z[i];
    const double rk = state.radii[k];

    double Bx, By, Bz;
    eval_B(state, h, rss, rk * ux, rk * uy, rk * uz, Bx, By, Bz);

    // Spherical unit vectors at the target direction. Same construction as the
    // old tangential_field module, including the pole fallback: at sin(theta)
    // = 0 the azimuth is undefined, and phi = 0 is the conventional choice.
    const double cos_t = uz;
    const double sin_t = std::sqrt(std::max(0.0, 1.0 - uz * uz));
    const double cos_p = (sin_t > 0.0) ? ux / sin_t : 1.0;
    const double sin_p = (sin_t > 0.0) ? uy / sin_t : 0.0;

    // e_theta = (cos_t cos_p, cos_t sin_p, -sin_t),  e_phi = (-sin_p, cos_p, 0)
    // e_r is the unit direction itself.
    //
    // eval_B already returns B = -grad(psi), so these projections are the field
    // components directly -- no extra sign flip (the FD module differentiated
    // psi and negated at the end, which is where its sign fix lived).
    state.b_r[idx3(k, i, N)] = Bx * ux + By * uy + Bz * uz;
    state.b_theta[idx3(k, i, N)] =
        Bx * cos_t * cos_p + By * cos_t * sin_p - Bz * sin_t;
    state.b_phi[idx3(k, i, N)] = -Bx * sin_p + By * cos_p;
  }
}
