// ---------------------------------------------------------------------------
// End-to-end, in-process pipelines in the same order the namelists specify.
// These catch module-ordering and state-sizing regressions that unit tests on
// individual modules cannot see.
// ---------------------------------------------------------------------------
#include "test_framework.hpp"
#include "test_helpers.hpp"
#include "grid3d.hpp"

#include <cmath>
#include <filesystem>
#include <string>
#include <vector>

using namespace pfstest;

namespace {

bool all_finite(const std::vector<double> &v) {
  for (double x : v)
    if (!std::isfinite(x))
      return false;
  return true;
}

} // namespace

PFS_TEST(integration, surface_pipeline_y43) {
  pfstest::TempDir tmp;
  RunConfig cfg;
  cfg.point_count = 162;
  cfg.grid_type = "uniform";
  cfg.boundary_conds = "y43";
  cfg.output_file = tmp.path("surface.csv");
  cfg.modules = {"latlon_grid", "boundary_conds", "potential", "b_field",
                 "output"};

  SimState st;
  for (const std::string &m : cfg.modules) {
    if (m == "latlon_grid")
      run_latlon(cfg, st);
    else if (m == "boundary_conds")
      run_bcs(cfg, st);
    else if (m == "potential")
      run_potential(cfg, st);
    else if (m == "b_field")
      run_bfield(cfg, st);
    else if (m == "output")
      run_output(cfg, st);
  }

  PFS_CHECK(std::filesystem::exists(cfg.output_file));
  PFS_CHECK(all_finite(st.potential));
  PFS_CHECK(all_finite(st.b_r));
  PFS_CHECK(all_finite(st.b_theta));
  PFS_CHECK(all_finite(st.b_phi));
  const pfstest::CsvTable t = read_csv(cfg.output_file);
  PFS_CHECK(static_cast<int>(t.rows.size()) == st.n_surface);
}

PFS_TEST(integration, three_d_pfss_pipeline) {
  pfstest::TempDir tmp;
  RunConfig cfg;
  cfg.point_count = 162;
  cfg.grid_type = "uniform";
  cfg.boundary_conds = "dipole";
  cfg.n_radial = 3;
  cfg.r_max = 2.5;
  cfg.radial_grid_type = "log";
  cfg.source_surface_radius = 2.5;
  cfg.output_file = tmp.path("pfss.csv");

  SimState st;
  run_latlon(cfg, st);
  run_radial(cfg, st);
  run_bcs(cfg, st);
  run_potential(cfg, st);
  run_bfield(cfg, st);
  run_output(cfg, st);

  PFS_CHECK(st.n_radial == 3);
  PFS_CHECK(st.potential.size() == 3u * st.n_surface);
  PFS_CHECK(std::filesystem::exists(tmp.path("pfss_r000.csv")));
  PFS_CHECK(std::filesystem::exists(tmp.path("pfss_r002.csv")));
  PFS_CHECK(std::filesystem::exists(tmp.path("pfss_shells.txt")));

  // Outer shell is the source surface: tangential field must be small.
  const int N = st.n_surface;
  const int k = 2;
  double max_tan = 0.0, max_br = 0.0;
  for (int i = 0; i < N; ++i) {
    max_tan = std::max(max_tan,
                       std::max(std::fabs(st.b_theta[idx3(k, i, N)]),
                                std::fabs(st.b_phi[idx3(k, i, N)])));
    max_br = std::max(max_br, std::fabs(st.b_r[idx3(k, i, N)]));
  }
  PFS_CHECK(max_br > 1e-6);
  PFS_CHECK_MSG(max_tan < 5e-2 * max_br,
                "PFSS outer shell tangential field too large: "
                    << max_tan << " vs " << max_br);
}

PFS_TEST(integration, icosahedral_pipeline) {
  pfstest::TempDir tmp;
  RunConfig cfg;
  cfg.icos_levels = 3;
  cfg.boundary_conds = "dipole";
  cfg.output_file = tmp.path("icos.csv");

  SimState st;
  run_icos(cfg, st);
  run_bcs(cfg, st);
  run_potential(cfg, st);
  run_output(cfg, st);

  PFS_CHECK(st.n_surface == 162);
  PFS_CHECK(all_finite(st.potential));
  PFS_CHECK(std::filesystem::exists(cfg.output_file));
}

PFS_TEST(integration, magnetogram_fieldline_pipeline) {
  pfstest::TempDir tmp;
  RunConfig cfg;
  cfg.magnetogram_file = source_path("initial_data/cr2077.gz").string();
  cfg.remove_monopole = true;
  cfg.fieldline_seed_mode = "flux";
  cfg.fieldline_n_seeds = 4;
  cfg.fieldline_max_steps = 30;
  cfg.write_output = false;
  cfg.fieldline_output_file = tmp.path("fl.csv");

  SimState st;
  MagnetogramModule().execute(cfg, st);
  PFS_CHECK(st.n_surface == 64800);
  PFS_CHECK_NOTHROW(FieldlineModule().execute(cfg, st));
  PFS_CHECK(std::filesystem::exists(cfg.fieldline_output_file));
  PFS_CHECK(std::filesystem::exists(tmp.path("fl_lines.txt")));
}
