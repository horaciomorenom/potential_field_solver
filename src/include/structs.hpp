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

  // Radial (3-D) extension. Defaults reproduce the surface-only solve exactly:
  // a single shell at r = 1.
  int n_radial = 1;                       // number of spherical shells
  double r_max = 1.0;                     // outermost radius (r_min is 1)
  std::string radial_grid_type = "uniform"; // reserved: uniform_log, ...

  // Source surface (PFSS). 0 (or negative) selects the open kernel: psi -> 0
  // at infinity, the historical behaviour. A positive value closes the domain
  // at r = R_ss with B_theta = B_phi = 0 there; the field is purely radial
  // above it and the kernel is undefined outside, so r_max must not exceed it.
  double source_surface_radius = 0.0;

  // Field-line tracing (fieldline_trace module). Lengths marked "0 = auto"
  // are derived at run time from the mean surface spacing h = sqrt(4*pi/N):
  // r_seed -> 1 + h, step -> 0.25*h, r_end -> 1 + 0.5*h; r_max -> R_ss when
  // source_surface_radius > 0, else 2.5.
  std::string fieldline_eval_mode = "direct"; // direct | interp (3-D b_field mesh)
  std::string fieldline_seed_mode = "grid";   // grid | flux | file
  std::string fieldline_seed_file; // ordered CSV x,y,z in solar radii
  int fieldline_batch_size = 0; // 0 = all seeds in one OpenMP loop
  bool fieldline_write_output = true;
  std::string fieldline_metrics_file; // append-only JSONL, optional
  std::string fieldline_diagnostics_file; // per-seed termination CSV, optional
  std::string fieldline_representative_file; // first 24 traces, optional
  int fieldline_n_theta = 8;    // grid mode: seed rows in colatitude
  int fieldline_n_phi = 16;     // grid mode: seed columns in longitude
  int fieldline_n_seeds = 128;  // flux mode: strongest-|B_r| surface points
  double fieldline_r_seed = 0.0;  // seed radius (0 = auto)
  double fieldline_step = 0.0;    // RK4 arc-length step (0 = auto)
  double fieldline_r_end = 0.0;   // footpoint termination radius (0 = auto)
  double fieldline_r_max = 0.0;   // open-field escape radius (0 = auto)
  int fieldline_max_steps = 10000; // per direction, per line
  std::string fieldline_output_file = "outputs/fieldlines.csv";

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

  // Radial shells. radii[k] is the radius of shell k; radii[0] == 1 is the
  // source surface. Defaults to a single shell at r = 1 so a pipeline without
  // the radial_grid module behaves exactly as the surface-only solver.
  std::vector<double> radii{1.0};
  int n_radial = 1;

  // Field values on the grid.
  //
  // potential is 3-D: length n_radial * n_surface, indexed via
  // idx3(k, i, n_surface) from grid3d.hpp. Shell 0 occupies the first
  // n_surface entries, so surface-only consumers read it unchanged.
  // grad_r / grad_theta / grad_phi are surface quantities (length n_surface).
  std::vector<double> potential; // scalar potential phi
  std::vector<double> grad_r;    // radial component of grad(phi)
  std::vector<double>
      grad_phi; // azimuthal component of grad(phi)  (longitude direction)
  std::vector<double>
      grad_theta; // polar component of grad(phi)      (co-latitude direction)

  // Magnetic field B = -grad(psi) evaluated directly from the differentiated
  // kernel by the b_field module (and analytically by exact_tangential_field).
  // 3-D: length n_radial * n_surface, indexed via idx3 exactly like potential.
  //
  // Deliberately separate from grad_r: that one is the INPUT boundary data the
  // integral sums over, and overwriting it would destroy the sources mid-solve
  // and break fieldline_trace downstream. On shell 0 the two should agree to
  // quadrature accuracy -- a useful check rather than a redundancy.
  std::vector<double> b_r;     // radial component of B
  std::vector<double> b_theta; // polar component of B     (co-latitude)
  std::vector<double> b_phi;   // azimuthal component of B (longitude)

  // Metadata set by each module
  int point_count = 0; // number of surface points (== n_surface)
  int n_surface = 0;   // surface point count, mirrors point_count
  double solve_residual = 0.0;
};
