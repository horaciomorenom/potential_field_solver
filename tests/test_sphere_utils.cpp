// ---------------------------------------------------------------------------
// sphere_utils.cpp: projection, spherical triangle area and monopole removal.
// ---------------------------------------------------------------------------
#include "test_framework.hpp"
#include "sphere_utils.hpp"

#include <cmath>
#include <vector>

PFS_TEST(sphere_utils, project_to_sphere_sets_radius) {
  std::vector<double> p{1.0, 2.0, 3.0};
  project_to_sphere(p, 2.5);
  const double norm = std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
  PFS_CHECK_CLOSE(norm, 2.5, 1e-14);
  // Direction is preserved.
  PFS_CHECK_CLOSE(p[0] / p[1], 0.5, 1e-14);

  std::vector<double> q{-3.0, 0.0, 4.0};
  project_to_sphere(q, 1.0);
  PFS_CHECK_CLOSE(std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2]), 1.0,
                  1e-14);
  PFS_CHECK_CLOSE(q[0], -0.6, 1e-14);
  PFS_CHECK_CLOSE(q[2], 0.8, 1e-14);
}

PFS_TEST(sphere_utils, triangle_area_octant_and_scaling) {
  const std::vector<double> a{1, 0, 0}, b{0, 1, 0}, c{0, 0, 1};
  PFS_CHECK_CLOSE(sphere_tri_area(a, b, c, 1.0), M_PI / 2.0, 1e-12);
  PFS_CHECK_CLOSE(sphere_tri_area(a, b, c, 2.0), 4.0 * M_PI / 2.0, 1e-12);
}

PFS_TEST(sphere_utils, triangle_area_degenerate_is_zero) {
  const std::vector<double> a{1, 0, 0}, b{1, 0, 0}, c{0, 1, 0};
  PFS_CHECK_NEAR(sphere_tri_area(a, b, c, 1.0), 0.0, 1e-12);
  PFS_CHECK_NEAR(sphere_tri_area(a, a, a, 1.0), 0.0, 1e-12);

  // Collinear vertices on the equator can make s - c slightly negative by
  // floating-point roundoff; area must be 0, never NaN.
  for (double th : {1e-5, 0.3, 1.0}) {
    const std::vector<double> p1{1.0, 0.0, 0.0};
    const std::vector<double> p2{std::cos(th), std::sin(th), 0.0};
    const std::vector<double> p3{std::cos(2.0 * th), std::sin(2.0 * th), 0.0};
    const double area = sphere_tri_area(p1, p2, p3, 1.0);
    PFS_CHECK(std::isfinite(area));
    PFS_CHECK_NEAR(area, 0.0, 1e-12);
  }
}

PFS_TEST(sphere_utils, triangle_area_small_triangle_precision) {
  // Right isosceles spherical triangle at the north pole with legs eps:
  // exact excess is 2 * atan(1 / cos(eps)) - pi/2 = 0.5 * eps^2 + O(eps^4).
  // The former acos(1 - 0.5*d^2) lost almost all precision by eps = 1e-6.
  for (double eps : {1e-3, 1e-5, 1e-6}) {
    const std::vector<double> p1{0.0, 0.0, 1.0};
    const std::vector<double> p2{std::sin(eps), 0.0, std::cos(eps)};
    const std::vector<double> p3{0.0, std::sin(eps), std::cos(eps)};
    const double got = sphere_tri_area(p1, p2, p3, 1.0);
    const double ref = 0.5 * eps * eps * (1.0 + eps * eps / 6.0);
    PFS_CHECK(std::isfinite(got));
    PFS_CHECK_CLOSE(got, ref, 1e-11);
  }
}

PFS_TEST(sphere_utils, project_to_sphere_zero_vector_throws) {
  std::vector<double> zero{0.0, 0.0, 0.0};
  PFS_CHECK_THROWS_MSG(project_to_sphere(zero, 1.0), "zero-length");
}

PFS_TEST(sphere_utils, subtract_area_weighted_mean) {
  std::vector<double> values{2.0, 4.0, 6.0, 8.0};
  const std::vector<double> areas{1.0, 1.0, 1.0, 1.0};
  const double mean = subtract_area_weighted_mean(values, areas);
  PFS_CHECK_CLOSE(mean, 5.0, 1e-14);
  // Every value becomes its deviation from the mean, so the *weighted sum* is
  // zero -- not the individual values.
  PFS_CHECK_NEAR(values[0], -3.0, 1e-14);
  PFS_CHECK_NEAR(values[1], -1.0, 1e-14);
  PFS_CHECK_NEAR(values[2], 1.0, 1e-14);
  PFS_CHECK_NEAR(values[3], 3.0, 1e-14);
  double ws = 0.0;
  for (std::size_t i = 0; i < values.size(); ++i)
    ws += values[i] * areas[i];
  PFS_CHECK_NEAR(ws, 0.0, 1e-14);
}

PFS_TEST(sphere_utils, subtract_area_weighted_mean_zero_area) {
  std::vector<double> values{1.0, 2.0, 3.0};
  const std::vector<double> areas{0.0, 0.0, 0.0};
  const double mean = subtract_area_weighted_mean(values, areas);
  PFS_CHECK_NEAR(mean, 0.0, 1e-15);
  PFS_CHECK_CLOSE(values[0], 1.0, 1e-15);
  PFS_CHECK_CLOSE(values[1], 2.0, 1e-15);
  PFS_CHECK_CLOSE(values[2], 3.0, 1e-15);
}
