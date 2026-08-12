#pragma once
#include <vector>

// Projects point p in-place onto sphere of given radius.
void project_to_sphere(std::vector<double> &p, double radius);

// Spherical triangle area (L'Huilier's theorem) for unit-sphere vertices.
double sphere_tri_area(const std::vector<double> &p1,
                       const std::vector<double> &p2,
                       const std::vector<double> &p3, double radius);

// Subtracts the area-weighted mean from values in-place and returns the
// subtracted mean. Used to remove the net monopole from magnetogram B_r
// (the boundary-integral Green's function assumes zero total signed flux).
double subtract_area_weighted_mean(std::vector<double> &values,
                                   const std::vector<double> &areas);
