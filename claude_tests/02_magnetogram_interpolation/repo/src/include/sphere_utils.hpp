#pragma once
#include <vector>

// Projects point p in-place onto sphere of given radius.
void project_to_sphere(std::vector<double>& p, double radius);

// Spherical triangle area (L'Huilier's theorem) for unit-sphere vertices.
double sphere_tri_area(const std::vector<double>& p1,
                       const std::vector<double>& p2,
                       const std::vector<double>& p3,
                       double radius);
