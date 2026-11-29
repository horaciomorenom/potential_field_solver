#include "modules/b_field_module.hpp"
#include "device_state.hpp"
#include "field_eval.hpp"
#include "grid3d.hpp"
#include "pfss_validation.hpp"
#include <Kokkos_Core.hpp>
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
  validate_source_surface(rss, state.radii, "b_field");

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

  // Upload surface sources, radii, and per-shell PFSS table to device.
  const SurfaceSourcesView src = upload_surface_sources(state);
  const Kokkos::View<double *> d_radii = upload_1d("radii", state.radii);
  const SourceSurfaceTable sst = build_source_surface_table(state.radii, rss);

  // 2D device Views (n_radial, N) with layout unspecified.
  Kokkos::View<double **> d_br("b_r", n_radial, N);
  Kokkos::View<double **> d_btheta("b_theta", n_radial, N);
  Kokkos::View<double **> d_bphi("b_phi", n_radial, N);

  Kokkos::parallel_for(
      "b_field_solve",
      Kokkos::MDRangePolicy<Kokkos::Rank<2>>({0, 0}, {n_radial, N}),
      KOKKOS_LAMBDA(const int k, const int i) {
        const double ux = src.x(i);
        const double uy = src.y(i);
        const double uz = src.z(i);
        const double rk = d_radii(k);

        double Bx, By, Bz;
        eval_B(src, sst, k, rk * ux, rk * uy, rk * uz, Bx, By, Bz);

        const double cos_t = uz;
        const double one_m_uz2 = 1.0 - uz * uz;
        const double sin_t = Kokkos::sqrt(one_m_uz2 > 0.0 ? one_m_uz2 : 0.0);
        const double cos_p = (sin_t > 0.0) ? ux / sin_t : 1.0;
        const double sin_p = (sin_t > 0.0) ? uy / sin_t : 0.0;

        d_br(k, i) = Bx * ux + By * uy + Bz * uz;
        d_btheta(k, i) = Bx * cos_t * cos_p + By * cos_t * sin_p - Bz * sin_t;
        d_bphi(k, i) = -Bx * sin_p + By * cos_p;
      });
  Kokkos::fence();

  download_2d_field(d_br, state.b_r);
  download_2d_field(d_btheta, state.b_theta);
  download_2d_field(d_bphi, state.b_phi);
}
