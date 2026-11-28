// ---------------------------------------------------------------------------
// magnetogram_module.cpp and magnetogram_interp_module.cpp: grid construction
// from a CEA FITS image, the row flip, monopole removal and both remap modes.
// ---------------------------------------------------------------------------
#include "test_framework.hpp"
#include "test_helpers.hpp"
#include "fits_utils.hpp"

#include <cmath>
#include <string>
#include <vector>

using namespace pfstest;

namespace {

std::string cr2077_path() {
  return source_path("initial_data/cr2077.gz").string();
}

} // namespace

PFS_TEST(magnetogram, builds_cea_matched_grid_and_copies_pixels) {
  RunConfig cfg;
  cfg.magnetogram_file = cr2077_path();
  cfg.remove_monopole = false; // check the raw copy

  SimState st;
  MagnetogramModule().execute(cfg, st);

  const FitsImage img = read_fits_gz(cfg.magnetogram_file);
  PFS_CHECK(st.n_surface == img.Nphi * img.Ntheta);
  PFS_CHECK(st.areas.size() == static_cast<std::size_t>(st.n_surface));

  // Equal-area CEA grid: constant weights summing to 4*pi.
  for (int i = 0; i < st.n_surface; ++i) {
    PFS_CHECK_CLOSE(std::sqrt(st.x[i] * st.x[i] + st.y[i] * st.y[i] +
                              st.z[i] * st.z[i]),
                    1.0, 1e-12);
    PFS_CHECK_CLOSE(st.areas[i], st.areas[0], 1e-14);
  }
  PFS_CHECK_CLOSE(sum(st.areas) / (4.0 * M_PI), 1.0, 1e-9);

  // FITS rows run south-to-north; the grid runs north-to-south, so row i of
  // the grid is row Ntheta-1-i of the image.
  for (int i : {0, 1, 45, 90, 179}) {
    for (int j : {0, 1, 180, 359}) {
      const int k = i * img.Nphi + j;
      const int fits_row = img.Ntheta - 1 - i;
      PFS_CHECK_NEAR(st.grad_r[k], img.pixels[fits_row * img.Nphi + j], 0.0);
    }
  }
}

PFS_TEST(magnetogram, remove_monopole_subtracts_weighted_mean) {
  RunConfig cfg;
  cfg.magnetogram_file = cr2077_path();
  cfg.remove_monopole = true;
  SimState st;
  MagnetogramModule().execute(cfg, st);

  const FitsImage img = read_fits_gz(cfg.magnetogram_file);
  const int Nphi = img.Nphi, Ntheta = img.Ntheta;
  std::vector<double> raw(static_cast<std::size_t>(Nphi) * Ntheta);
  for (int i = 0; i < Ntheta; ++i)
    for (int j = 0; j < Nphi; ++j)
      raw[i * Nphi + j] = img.pixels[(Ntheta - 1 - i) * Nphi + j];

  const double mean = weighted_mean(raw, st.areas);
  double num = 0.0, den = 0.0;
  for (int i = 0; i < st.n_surface; ++i) {
    PFS_CHECK_CLOSE(st.grad_r[i], raw[i] - mean, 1e-13);
    num += st.grad_r[i] * st.areas[i];
    den += std::fabs(st.grad_r[i]) * st.areas[i];
  }
  PFS_CHECK_MSG(std::fabs(num) / den < 1e-12,
                "residual net flux = " << std::fabs(num) / den);
}

PFS_TEST(magnetogram, module_error_paths) {
  {
    RunConfig cfg; // magnetogram_file empty
    SimState st;
    PFS_CHECK_THROWS_MSG(MagnetogramModule().execute(cfg, st),
                         "magnetogram_file not set");
  }
  {
    RunConfig cfg;
    cfg.magnetogram_file = "/nonexistent/nope.gz";
    SimState st;
    PFS_CHECK_THROWS_MSG(MagnetogramModule().execute(cfg, st), "cannot open");
  }
}

PFS_TEST(magnetogram, interp_bilinear_constant_image) {
  pfstest::TempDir tmp;
  pfstest::SyntheticFits s;
  s.bitpix = -32;
  s.naxis1 = 4;
  s.naxis2 = 4;
  s.values.assign(16, 3.0);
  const std::string path = tmp.path("const.gz");
  pfstest::write_synthetic_fits(path, s);

  RunConfig cfg;
  cfg.point_count = 12; // N = 8
  cfg.grid_type = "uniform";
  cfg.magnetogram_file = path;
  cfg.interp_method = "bilinear";
  cfg.remove_monopole = false;

  SimState st;
  run_latlon(cfg, st);
  PFS_CHECK_NOTHROW(MagnetogramInterpModule().execute(cfg, st));
  for (int i = 0; i < st.n_surface; ++i)
    PFS_CHECK_CLOSE(st.grad_r[i], 3.0, 1e-12);
}

PFS_TEST(magnetogram, interp_conservative_preserves_flux) {
  RunConfig cfg;
  cfg.point_count = 162;
  cfg.grid_type = "uniform";
  cfg.magnetogram_file = cr2077_path();
  cfg.interp_method = "conservative";
  cfg.remove_monopole = false;

  SimState st;
  run_latlon(cfg, st);
  PFS_CHECK_NOTHROW(MagnetogramInterpModule().execute(cfg, st));

  const FitsImage img = read_fits_gz(cfg.magnetogram_file);
  const double A_src =
      (2.0 / img.Ntheta) * (2.0 * M_PI / img.Nphi);
  const double src_flux = sum(img.pixels) * A_src;

  double dst_flux = 0.0;
  for (int i = 0; i < st.n_surface; ++i)
    dst_flux += st.grad_r[i] * st.areas[i];

  PFS_CHECK_MSG(std::fabs(dst_flux - src_flux) /
                        std::max(1e-30, std::fabs(src_flux)) <
                    1e-12,
                "flux not conserved: src=" << src_flux << " dst=" << dst_flux);
}

PFS_TEST(magnetogram, interp_conservative_latlon_refine_and_constant) {
  // Synthetic coarse 8x4 constant map (B_r = 3.0) remapped onto much finer
  // lat-lon grids (N = 162, 5x finer than source). Previously nearest-vertex
  // binning left most cells at 0 and distorted constant fields; exact overlap
  // preserves constants with zero holes and exact total flux.
  pfstest::TempDir tmp;
  pfstest::SyntheticFits s;
  s.bitpix = -32;
  s.naxis1 = 8;
  s.naxis2 = 4;
  s.values.assign(32, 3.0);
  const std::string path = tmp.path("coarse_const.gz");
  pfstest::write_synthetic_fits(path, s);
  const double src_flux = 3.0 * 4.0 * M_PI;

  for (const char *gtype : {"uniform_cos_theta", "gauss_legendre", "uniform"}) {
    RunConfig cfg;
    cfg.point_count = 162;
    cfg.grid_type = gtype;
    cfg.magnetogram_file = path;
    cfg.interp_method = "conservative";
    cfg.remove_monopole = false;

    SimState st;
    run_latlon(cfg, st);
    PFS_CHECK_NOTHROW(MagnetogramInterpModule().execute(cfg, st));

    double dst_flux = 0.0;
    for (int i = 0; i < st.n_surface; ++i)
      dst_flux += st.grad_r[i] * st.areas[i];
    PFS_CHECK_CLOSE(dst_flux, src_flux, 1e-11);

    // On equal-area and Gauss-Legendre grids sum(areas) == 4*pi so every cell
    // equals 3.0 exactly; on uniform lat-lon every cell equals 3.0 * 4*pi /
    // sum(areas) identically (zero cell-to-cell jitter, zero holes).
    const double expected = 3.0 * (4.0 * M_PI / sum(st.areas));
    for (int i = 0; i < st.n_surface; ++i)
      PFS_CHECK_CLOSE(st.grad_r[i], expected, 1e-10);
  }
}

PFS_TEST(magnetogram, interp_conservative_icosahedral_flux_and_refine) {
  // Coarsening CR2077 onto an icosahedral grid must conserve total flux.
  {
    RunConfig cfg;
    cfg.icos_levels = 3; // N = 162
    cfg.magnetogram_file = cr2077_path();
    cfg.interp_method = "conservative";
    cfg.remove_monopole = false;

    SimState st;
    run_icos(cfg, st);
    PFS_CHECK_NOTHROW(MagnetogramInterpModule().execute(cfg, st));

    const FitsImage img = read_fits_gz(cfg.magnetogram_file);
    const double A_src = (2.0 / img.Ntheta) * (2.0 * M_PI / img.Nphi);
    const double src_flux = sum(img.pixels) * A_src;
    double dst_flux = 0.0;
    for (int i = 0; i < st.n_surface; ++i)
      dst_flux += st.grad_r[i] * st.areas[i];
    PFS_CHECK_MSG(std::fabs(dst_flux - src_flux) /
                          std::max(1e-30, std::fabs(src_flux)) <
                      1e-12,
                  "icos flux not conserved: src=" << src_flux
                                                  << " dst=" << dst_flux);
  }

  // Refining a coarse 8x4 constant map onto icosahedral level 3 (162 points)
  // must conserve flux and leave no zero holes.
  {
    pfstest::TempDir tmp;
    pfstest::SyntheticFits s;
    s.bitpix = -32;
    s.naxis1 = 8;
    s.naxis2 = 4;
    s.values.assign(32, 3.0);
    const std::string path = tmp.path("coarse_const_ico.gz");
    pfstest::write_synthetic_fits(path, s);

    RunConfig cfg;
    cfg.icos_levels = 3;
    cfg.magnetogram_file = path;
    cfg.interp_method = "conservative";
    cfg.remove_monopole = false;

    SimState st;
    run_icos(cfg, st);
    PFS_CHECK_NOTHROW(MagnetogramInterpModule().execute(cfg, st));

    double dst_flux = 0.0;
    for (int i = 0; i < st.n_surface; ++i) {
      PFS_CHECK_MSG(st.grad_r[i] > 0.5,
                    "empty/starved icosahedral cell " << i << ": "
                                                      << st.grad_r[i]);
      dst_flux += st.grad_r[i] * st.areas[i];
    }
    PFS_CHECK_CLOSE(dst_flux, 3.0 * 4.0 * M_PI, 1e-11);
  }
}

PFS_TEST(magnetogram, interp_error_paths) {
  {
    RunConfig cfg;
    SimState st; // no grid
    PFS_CHECK_THROWS_MSG(MagnetogramInterpModule().execute(cfg, st),
                         "magnetogram_file not set");
  }
  {
    RunConfig cfg;
    cfg.magnetogram_file = cr2077_path();
    SimState st; // still no grid
    PFS_CHECK_THROWS_MSG(MagnetogramInterpModule().execute(cfg, st),
                         "grid not initialised");
  }
  {
    RunConfig cfg;
    cfg.point_count = 12;
    cfg.grid_type = "uniform";
    cfg.magnetogram_file = cr2077_path();
    cfg.interp_method = "cubic";
    SimState st;
    run_latlon(cfg, st);
    PFS_CHECK_THROWS_MSG(MagnetogramInterpModule().execute(cfg, st),
                         "unknown interp_method");
  }
}
