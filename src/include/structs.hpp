#pragma once
#include <string>
#include <vector>

// ---------------------------------------------------------------------------
// RunConfig: parsed from namelist.txt at startup
// ---------------------------------------------------------------------------
struct RunConfig {
  int point_count = 256;
  std::string grid_type = "uniform";
  int icos_levels = 3; // refinement levels for icosahedral grid
  std::string boundary_conds = "dipole";
  bool write_output = true;
  std::string output_file = "results.csv";
  std::string magnetogram_file; // path to gzipped FITS magnetogram
  std::string interp_method;    // interpolation method: bilinear, conservative
  bool remove_monopole = true;  // subtract area-weighted mean B_r from
                                // magnetogram data (Green's function assumes
                                // zero net flux)
  std::vector<std::string> modules; // pipeline execution order
};

// ---------------------------------------------------------------------------
// SimState: mutable simulation state passed through the pipeline
// ---------------------------------------------------------------------------
struct SimState {
  // Grid point coordinates. For planar grids z is 0; for sphere grids all three
  // are set.
  std::vector<double> x;
  std::vector<double> y;
  std::vector<double> z;

  // Quadrature weights (areas on the sphere, dx on a line, etc.)
  std::vector<double> areas;

  // Adjacency: neighbors[i] holds the indices of the 5 or 6 grid points
  // sharing a triangle edge with point i (unordered). Populated for
  // icosahedral grids.
  std::vector<std::vector<int>> neighbors;

  // Field values on the grid
  std::vector<double> potential; // scalar potential phi
  std::vector<double> grad_r;    // radial component of grad(phi)
  std::vector<double>
      grad_phi; // azimuthal component of grad(phi)  (longitude direction)
  std::vector<double>
      grad_theta; // polar component of grad(phi)      (co-latitude direction)

  // Metadata set by each module
  int point_count = 0;
  double solve_residual = 0.0;
};
