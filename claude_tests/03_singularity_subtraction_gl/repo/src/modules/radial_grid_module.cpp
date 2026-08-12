#include "modules/radial_grid_module.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>

// ---------------------------------------------------------------------------
// RadialGridModule: uniform, node-centred radial grid of spherical shells.
//
//   r_k = 1 + k*dr,   dr = (r_max - 1) / (n_radial - 1),   k = 0 .. n_radial-1
//
// Shell 0 lands exactly on the source surface r = 1, where the singular
// self-interaction term of the boundary integral is known analytically, so the
// k = 0 slice is identical to the surface-only solve. Shells above the surface
// are strictly non-singular (|x_t - x_s| >= r_k - 1 > 0).
//
// Near-field caveat: for 0 < r_k - 1 << h, where h ~ sqrt(4*pi/N) is the mean
// surface point spacing, the quadrature sits in the near-singular regime. The
// 2/R term is then dominated by the single nearest source, and the error grows
// like h^2/(r-1) -- measured at N = 2048 on the y43 case:
//
//   (r-1)/h    0.001    0.01    0.26    1.0    2.0     (r = 1 exactly: 3.9e-2)
//   L2 error   1.0e+1   1.3e0   2.1e-2  2.8e-4 2.5e-6
//
// so shells very close to the surface are dramatically WORSE than the surface
// itself, where the self-term is analytic. Keep dr >~ h; a warning is emitted
// otherwise.
// ---------------------------------------------------------------------------
void RadialGridModule::execute(const RunConfig &cfg, SimState &state) {
  if (state.point_count == 0)
    throw std::runtime_error(
        "RadialGridModule: no surface grid. Run latlon_grid or icos_grid "
        "before radial_grid.");

  if (cfg.n_radial < 1)
    throw std::runtime_error("RadialGridModule: n_radial must be >= 1, got " +
                             std::to_string(cfg.n_radial));
  if (cfg.r_max < 1.0)
    throw std::runtime_error(
        "RadialGridModule: r_max must be >= 1 (the source surface), got " +
        std::to_string(cfg.r_max));
  if (cfg.n_radial > 1 && cfg.r_max == 1.0)
    throw std::runtime_error("RadialGridModule: n_radial > 1 requires r_max > 1.");

  if (cfg.radial_grid_type != "uniform")
    throw std::runtime_error("RadialGridModule: unknown radial_grid_type: " +
                             cfg.radial_grid_type + ". Supported: 'uniform'.");

  const int n_surface = state.point_count;
  const int n_radial = cfg.n_radial;

  state.n_surface = n_surface;
  state.n_radial = n_radial;
  state.radii.assign(n_radial, 1.0);

  if (n_radial > 1) {
    const double dr = (cfg.r_max - 1.0) / (n_radial - 1);
    for (int k = 0; k < n_radial; ++k)
      state.radii[k] = 1.0 + k * dr;

    // Mean surface spacing on the unit sphere: 4*pi/N area per point.
    const double h = std::sqrt(4.0 * M_PI / n_surface);
    if (dr < h)
      std::cout << "\n  [warning] radial spacing dr = " << dr
                << " is below the mean surface spacing h = " << h
                << "; shells within ~h of r = 1 fall in the near-singular "
                   "quadrature band, where the error grows like h^2/(r-1) and "
                   "can far exceed the error on the surface itself.";
  }

  // Grow the potential to the full 3-D size. Shell 0 keeps the first n_surface
  // entries, so anything already written there survives.
  state.potential.resize(static_cast<std::size_t>(n_radial) * n_surface, 0.0);
}
