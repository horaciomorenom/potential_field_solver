#pragma once
#include "greens.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

// ---------------------------------------------------------------------------
// Host-only validation for source_surface_radius. Kept separate from
// greens.hpp so that the kernel header stays pure arithmetic (no exceptions,
// no std::string/vector) and Kokkos device-ready.
//
// Convention: rss <= 0 selects the open kernel (psi -> 0 at infinity) and is
// always valid. Any positive rss (or NaN) activates PFSS and must satisfy:
//   * finite and rss > 1 (strictly outside the unit source sphere);
//   * r_max <= rss (the PFSS kernel is undefined above R_ss);
//   * ss_lmax(rss, rss) < SS_MAX_L (so the correction series is not silently
//     truncated at the compile-time cap).
// ---------------------------------------------------------------------------
inline void validate_source_surface(double rss, double r_max,
                                    const char *caller) {
  if (rss <= 0.0)
    return;
  if (!std::isfinite(rss) || rss <= 1.0)
    throw std::runtime_error(std::string(caller) +
                             ": source_surface_radius must be > 1, got " +
                             std::to_string(rss));
  if (r_max > rss)
    throw std::runtime_error(
        std::string(caller) + ": r_max (" + std::to_string(r_max) +
        ") exceeds source_surface_radius (" + std::to_string(rss) +
        "). The PFSS kernel is undefined above the source surface.");
  if (ss_lmax(rss, rss) >= SS_MAX_L)
    throw std::runtime_error(
        std::string(caller) + ": source_surface_radius " + std::to_string(rss) +
        " is too close to 1 -- the PFSS correction series would need more "
        "than " +
        std::to_string(SS_MAX_L) +
        " terms. Physical source surfaces are 1.5 to 3.5.");
}

inline void validate_source_surface(double rss,
                                    const std::vector<double> &radii,
                                    const char *caller) {
  double r_max = 1.0;
  for (double r : radii)
    r_max = std::max(r_max, r);
  validate_source_surface(rss, r_max, caller);
}
