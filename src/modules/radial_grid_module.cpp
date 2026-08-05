#include "modules/radial_grid_module.hpp"
#include "greens.hpp"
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
// Near field: shells with r_k - 1 < h, where h ~ sqrt(4*pi/N) is the mean
// surface point spacing, sit in the near-singular regime of the quadrature.
// PotentialModule handles that band with singularity subtraction, so no
// restriction on dr is needed -- see use_subtraction() in
// potential_module.cpp. Before that correction existed the error there grew
// like h^2/(r-1) and reached O(10) at (r-1)/h ~ 1e-3; it is now flat across
// the band.
//
// Placing many shells inside r - 1 < h is still of little value: they carry
// almost the same information. That is an efficiency remark, not an accuracy
// one, so it is not warned about.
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

  // Source surface, when one is set. The PFSS kernel is defined only inside
  // it: above R_ss the field is purely radial and psi is identically zero, so
  // a shell out there is not something the boundary integral can evaluate.
  const double rss = cfg.source_surface_radius;
  if (rss > 0.0) {
    if (rss <= 1.0)
      throw std::runtime_error(
          "RadialGridModule: source_surface_radius must be > 1, got " +
          std::to_string(rss));
    if (cfg.r_max > rss)
      throw std::runtime_error(
          "RadialGridModule: r_max (" + std::to_string(cfg.r_max) +
          ") exceeds source_surface_radius (" + std::to_string(rss) +
          "). The PFSS kernel is undefined above the source surface.");
    // Guard the correction-series cap in greens.hpp rather than silently
    // truncating it. ss_lmax is worst at the top of the domain.
    if (ss_lmax(rss, rss) >= SS_MAX_L)
      throw std::runtime_error(
          "RadialGridModule: source_surface_radius " + std::to_string(rss) +
          " is too close to 1 -- the PFSS correction series would need more "
          "than " + std::to_string(SS_MAX_L) +
          " terms. Physical source surfaces are 1.5 to 3.5.");
  }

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
  }

  // Grow the potential to the full 3-D size. Shell 0 keeps the first n_surface
  // entries, so anything already written there survives.
  state.potential.resize(static_cast<std::size_t>(n_radial) * n_surface, 0.0);
}
