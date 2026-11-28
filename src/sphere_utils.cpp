#include "sphere_utils.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

void project_to_sphere(std::vector<double> &p, double radius) {
  const double norm = std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
  if (norm == 0.0)
    throw std::runtime_error("project_to_sphere: zero-length vector");
  const double scale = radius / norm;
  for (auto &v : p)
    v *= scale;
}

double sphere_tri_area(const std::vector<double> &p1,
                       const std::vector<double> &p2,
                       const std::vector<double> &p3, double radius) {
  // L'Huilier's theorem via the chord half-angle identity:
  //   angle(u, v) = 2 * asin(|u - v| / 2)
  // Avoids the catastrophic cancellation of acos(1 - 0.5 * |u - v|^2) on small
  // triangles (high icosahedral refinement levels) and clamps against negative
  // roundoff in degenerate / collinear cases.
  auto chord_angle = [](const std::vector<double> &u,
                        const std::vector<double> &v) {
    const double dx = u[0] - v[0];
    const double dy = u[1] - v[1];
    const double dz = u[2] - v[2];
    const double half_d = 0.5 * std::sqrt(dx * dx + dy * dy + dz * dz);
    return 2.0 * std::asin(std::min(1.0, half_d));
  };

  const double a = chord_angle(p2, p3);
  const double b = chord_angle(p3, p1);
  const double c = chord_angle(p1, p2);
  const double s = 0.5 * (a + b + c);
  const double z = std::tan(0.5 * s) *
                   std::tan(0.5 * std::max(0.0, s - a)) *
                   std::tan(0.5 * std::max(0.0, s - b)) *
                   std::tan(0.5 * std::max(0.0, s - c));
  return 4.0 * radius * radius * std::atan(std::sqrt(std::max(0.0, z)));
}

double subtract_area_weighted_mean(std::vector<double> &values,
                                   const std::vector<double> &areas) {
  double sum = 0.0, total_area = 0.0;
  for (size_t i = 0; i < values.size(); ++i) {
    sum += values[i] * areas[i];
    total_area += areas[i];
  }
  if (total_area <= 0.0)
    return 0.0;
  const double mean = sum / total_area;
  for (auto &v : values)
    v -= mean;
  return mean;
}
