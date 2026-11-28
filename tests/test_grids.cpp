// ---------------------------------------------------------------------------
// Grid modules: lat-lon (3 spacing rules), radial shells and the icosahedral
// grid. Checks geometry, quadrature weights and every documented validation.
// ---------------------------------------------------------------------------
#include "test_framework.hpp"
#include "test_helpers.hpp"

#include <algorithm>
#include <cmath>

using namespace pfstest;

namespace {

double norm3(double x, double y, double z) {
  return std::sqrt(x * x + y * y + z * z);
}

double total_area(const SimState &st) {
  return pfstest::sum(st.areas);
}

bool descending(const std::vector<double> &v) {
  for (std::size_t i = 1; i < v.size(); ++i)
    if (v[i] >= v[i - 1] + 1e-14)
      return false;
  return true;
}

} // namespace

PFS_TEST(grids, latlon_uniform_geometry) {
  RunConfig cfg;
  cfg.point_count = 162;
  cfg.grid_type = "uniform";
  SimState st;
  run_latlon(cfg, st);

  PFS_CHECK(st.n_surface == 162);
  PFS_CHECK(st.point_count == 162);
  for (int i = 0; i < st.n_surface; ++i) {
    PFS_CHECK_CLOSE(norm3(st.x[i], st.y[i], st.z[i]), 1.0, 1e-12);
    PFS_CHECK(st.areas[i] > 0.0);
  }
  PFS_CHECK_CLOSE(total_area(st) / (4.0 * M_PI), 1.0, 5e-2);
  PFS_CHECK(descending(st.z));
}

PFS_TEST(grids, latlon_uniform_cos_theta_equal_area) {
  RunConfig cfg;
  cfg.point_count = 162;
  cfg.grid_type = "uniform_cos_theta";
  SimState st;
  run_latlon(cfg, st);

  PFS_CHECK(st.n_surface == 162);
  for (int i = 0; i < st.n_surface; ++i)
    PFS_CHECK_CLOSE(norm3(st.x[i], st.y[i], st.z[i]), 1.0, 1e-12);
  // Equal-area weights: every cell has the same area and they sum to 4*pi.
  for (int i = 0; i < st.n_surface; ++i)
    PFS_CHECK_CLOSE(st.areas[i], st.areas[0], 1e-14);
  PFS_CHECK_CLOSE(total_area(st) / (4.0 * M_PI), 1.0, 1e-12);
  PFS_CHECK(descending(st.z));
}

PFS_TEST(grids, latlon_gauss_legendre_exactness) {
  RunConfig cfg;
  cfg.point_count = 162; // Ntheta = 9, Nphi = 18
  cfg.grid_type = "gauss_legendre";
  SimState st;
  run_latlon(cfg, st);

  PFS_CHECK(st.n_surface == 162);
  for (int i = 0; i < st.n_surface; ++i)
    PFS_CHECK_CLOSE(norm3(st.x[i], st.y[i], st.z[i]), 1.0, 1e-12);

  // Sum of weights is 4*pi to machine precision.
  PFS_CHECK_CLOSE(total_area(st) / (4.0 * M_PI), 1.0, 1e-12);

  // GL integrates polynomials up to degree 2*Ntheta-1 exactly, so every
  // Legendre moment of degree >= 1 vanishes.
  for (int l = 1; l <= 6; ++l) {
    double mom = 0.0;
    for (int i = 0; i < st.n_surface; ++i) {
      // P_l by recurrence.
      double p0 = 1.0, p1 = st.z[i];
      double p = (l == 0) ? p0 : p1;
      for (int k = 2; k <= l; ++k) {
        const double pk = ((2 * k - 1) * st.z[i] * p1 - (k - 1) * p0) / k;
        p0 = p1;
        p1 = pk;
      }
      if (l == 1)
        p = p1;
      mom += st.areas[i] * p;
    }
    PFS_CHECK_NEAR(mom, 0.0, 1e-12);
  }
  PFS_CHECK(descending(st.z));
}

PFS_TEST(grids, latlon_unknown_grid_type_throws) {
  RunConfig cfg;
  cfg.point_count = 162;
  cfg.grid_type = "invalid_grid_type";
  SimState st;
  PFS_CHECK_THROWS_MSG(run_latlon(cfg, st), "unknown grid_type");
}

PFS_TEST(grids, radial_uniform_and_log) {
  RunConfig cfg;
  cfg.point_count = 12;
  cfg.grid_type = "uniform";
  cfg.n_radial = 4;
  cfg.r_max = 2.0;
  cfg.radial_grid_type = "uniform";
  SimState st;
  run_latlon(cfg, st);
  run_radial(cfg, st);

  PFS_REQUIRE(st.radii.size() == 4);
  PFS_CHECK_CLOSE(st.radii[0], 1.0, 1e-15);
  PFS_CHECK_CLOSE(st.radii[3], 2.0, 1e-15);
  for (int k = 1; k < 4; ++k)
    PFS_CHECK_CLOSE(st.radii[k] - st.radii[k - 1], 1.0 / 3.0, 1e-13);

  cfg.radial_grid_type = "log";
  cfg.n_radial = 5;
  cfg.r_max = 2.5;
  SimState lt;
  run_latlon(cfg, lt);
  run_radial(cfg, lt);
  PFS_REQUIRE(lt.radii.size() == 5);
  PFS_CHECK_CLOSE(lt.radii[0], 1.0, 1e-15);
  PFS_CHECK_CLOSE(lt.radii[4], 2.5, 1e-15); // top set exactly to r_max
  for (int k = 1; k < 5; ++k)
    PFS_CHECK_CLOSE(lt.radii[k] / lt.radii[k - 1], lt.radii[1] / lt.radii[0],
                    1e-13);
}

PFS_TEST(grids, radial_grows_potential_preserving_shell0) {
  RunConfig cfg;
  cfg.point_count = 12;
  cfg.grid_type = "uniform";
  cfg.n_radial = 3;
  cfg.r_max = 2.5;
  SimState st;
  run_latlon(cfg, st);
  st.potential[0] = 42.0;
  run_radial(cfg, st);
  PFS_CHECK(st.potential.size() == static_cast<std::size_t>(3 * st.n_surface));
  PFS_CHECK_CLOSE(st.potential[0], 42.0, 1e-15);
}

PFS_TEST(grids, radial_validation_throws) {
  RunConfig cfg;
  cfg.point_count = 12;
  cfg.grid_type = "uniform";

  { // no surface grid
    SimState st;
    PFS_CHECK_THROWS_MSG(run_radial(cfg, st), "no surface grid");
  }

  { // n_radial < 1
    SimState st;
    run_latlon(cfg, st);
    RunConfig c = cfg;
    c.n_radial = 0;
    PFS_CHECK_THROWS_MSG(run_radial(c, st), "n_radial must be >= 1");
  }
  { // r_max < 1
    SimState st;
    run_latlon(cfg, st);
    RunConfig c = cfg;
    c.r_max = 0.5;
    PFS_CHECK_THROWS_MSG(run_radial(c, st), "r_max must be >= 1");
  }
  { // n_radial > 1 needs r_max > 1
    SimState st;
    run_latlon(cfg, st);
    RunConfig c = cfg;
    c.n_radial = 2;
    c.r_max = 1.0;
    PFS_CHECK_THROWS_MSG(run_radial(c, st), "requires r_max > 1");
  }
  { // source surface must exceed r = 1
    SimState st;
    run_latlon(cfg, st);
    RunConfig c = cfg;
    c.source_surface_radius = 1.0;
    PFS_CHECK_THROWS_MSG(run_radial(c, st), "source_surface_radius must be > 1");
  }
  { // r_max above the source surface
    SimState st;
    run_latlon(cfg, st);
    RunConfig c = cfg;
    c.n_radial = 2;
    c.r_max = 2.5;
    c.source_surface_radius = 2.0;
    PFS_CHECK_THROWS_MSG(run_radial(c, st), "exceeds source_surface_radius");
  }
  { // source surface too close to 1 for the correction cap
    SimState st;
    run_latlon(cfg, st);
    RunConfig c = cfg;
    c.n_radial = 2;
    c.r_max = 1.05;
    c.source_surface_radius = 1.05;
    PFS_CHECK_THROWS_MSG(run_radial(c, st), "too close to 1");
  }
  { // unknown radial spacing
    SimState st;
    run_latlon(cfg, st);
    RunConfig c = cfg;
    c.radial_grid_type = "quadratic";
    PFS_CHECK_THROWS_MSG(run_radial(c, st), "unknown radial_grid_type");
  }
}

PFS_TEST(grids, icos_level3_geometry_and_adjacency) {
  RunConfig cfg;
  cfg.icos_levels = 3;
  SimState st;
  run_icos(cfg, st);

  PFS_CHECK(st.n_surface == 162);
  for (int i = 0; i < st.n_surface; ++i) {
    PFS_CHECK_CLOSE(norm3(st.x[i], st.y[i], st.z[i]), 1.0, 1e-6);
    PFS_CHECK(st.areas[i] > 0.0);
  }
  PFS_CHECK_CLOSE(total_area(st) / (4.0 * M_PI), 1.0, 5e-3);

  PFS_REQUIRE(static_cast<int>(st.neighbors.size()) == st.n_surface);
  for (int i = 0; i < st.n_surface; ++i) {
    const auto &nb = st.neighbors[i];
    PFS_CHECK_MSG(nb.size() == 5 || nb.size() == 6,
                  "point " << i << " has " << nb.size() << " neighbors");
    for (int j : nb) {
      PFS_CHECK(j >= 0 && j < st.n_surface);
      PFS_CHECK(j != i);
      const auto &back = st.neighbors[j];
      PFS_CHECK_MSG(std::find(back.begin(), back.end(), i) != back.end(),
                    "adjacency not symmetric for " << i << " -> " << j);
    }
  }
}

PFS_TEST(grids, icos_bad_level_throws) {
  RunConfig cfg;
  cfg.icos_levels = 0;
  SimState st;
  PFS_CHECK_THROWS_MSG(run_icos(cfg, st), "icos_levels must be >= 1");
}
