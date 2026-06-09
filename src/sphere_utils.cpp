#include "sphere_utils.hpp"
#include <cmath>

void project_to_sphere(std::vector<double> &p, double radius) {
  double norm = std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
  for (auto &v : p)
    v *= radius / norm;
}

double sphere_tri_area(const std::vector<double> &p1,
                       const std::vector<double> &p2,
                       const std::vector<double> &p3, double radius) {
  // L'Huilier's theorem: area via half-angle formula on unit sphere.
  auto sub = [](const std::vector<double> &a, const std::vector<double> &b) {
    return std::vector<double>{a[0] - b[0], a[1] - b[1], a[2] - b[2]};
  };
  auto sq = [](const std::vector<double> &v) {
    return v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
  };

  auto d23 = sub(p2, p3);
  auto d31 = sub(p3, p1);
  auto d12 = sub(p1, p2);

  double a = std::acos(1.0 - 0.5 * sq(d23));
  double b = std::acos(1.0 - 0.5 * sq(d31));
  double c = std::acos(1.0 - 0.5 * sq(d12));
  double s = (a + b + c) / 2.0;
  double z = std::tan(s / 2) * std::tan((s - a) / 2) * std::tan((s - b) / 2) *
             std::tan((s - c) / 2);
  return 4.0 * radius * radius * std::atan(std::sqrt(z));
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
