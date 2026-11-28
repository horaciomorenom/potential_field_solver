// ---------------------------------------------------------------------------
// output_module.cpp: single-shell CSV round-trip, the multi-shell file layout
// and manifest, and the b_field / grad_r column fallback.
// ---------------------------------------------------------------------------
#include "test_framework.hpp"
#include "test_helpers.hpp"
#include "grid3d.hpp"

#include <filesystem>
#include <fstream>
#include <string>

using namespace pfstest;

PFS_TEST(output, single_shell_round_trip) {
  pfstest::TempDir tmp;
  RunConfig cfg;
  cfg.point_count = 12; // Ntheta = 2, Nphi = 4, N = 8
  cfg.grid_type = "uniform";
  cfg.boundary_conds = "dipole";
  cfg.output_file = tmp.path("surface.csv");

  SimState st;
  run_latlon(cfg, st);
  run_bcs(cfg, st);
  run_potential(cfg, st);
  run_bfield(cfg, st);
  run_output(cfg, st);

  PFS_REQUIRE(std::filesystem::exists(cfg.output_file));
  const pfstest::CsvTable t = read_csv(cfg.output_file);

  PFS_REQUIRE(t.header.size() == 8);
  PFS_CHECK(t.header[0] == "x");
  PFS_CHECK(t.header[1] == "y");
  PFS_CHECK(t.header[2] == "z");
  PFS_CHECK(t.header[3] == "area");
  PFS_CHECK(t.header[4] == "potential");
  PFS_CHECK(t.header[5] == "grad_r");
  PFS_CHECK(t.header[6] == "grad_phi");
  PFS_CHECK(t.header[7] == "grad_theta");
  PFS_REQUIRE(static_cast<int>(t.rows.size()) == st.n_surface);

  for (int i = 0; i < st.n_surface; ++i) {
    PFS_CHECK_NEAR(t.rows[i][0], st.x[i], 0.0);
    PFS_CHECK_NEAR(t.rows[i][1], st.y[i], 0.0);
    PFS_CHECK_NEAR(t.rows[i][2], st.z[i], 0.0);
    PFS_CHECK_NEAR(t.rows[i][3], st.areas[i], 0.0);
    PFS_CHECK_NEAR(t.rows[i][4], st.potential[i], 0.0);
    PFS_CHECK_NEAR(t.rows[i][5], st.b_r[i], 0.0);
    PFS_CHECK_NEAR(t.rows[i][6], st.b_phi[i], 0.0);
    PFS_CHECK_NEAR(t.rows[i][7], st.b_theta[i], 0.0);
  }
}

PFS_TEST(output, multi_shell_layout_and_manifest) {
  pfstest::TempDir tmp;
  RunConfig cfg;
  cfg.point_count = 12;
  cfg.grid_type = "uniform";
  cfg.boundary_conds = "dipole";
  cfg.n_radial = 3;
  cfg.r_max = 2.0;
  cfg.output_file = tmp.path("layered.csv");

  SimState st;
  run_latlon(cfg, st);
  run_radial(cfg, st);
  run_bcs(cfg, st);
  run_potential(cfg, st);
  run_bfield(cfg, st);
  run_output(cfg, st);

  const std::string f0 = tmp.path("layered_r000.csv");
  const std::string f1 = tmp.path("layered_r001.csv");
  const std::string f2 = tmp.path("layered_r002.csv");
  const std::string manifest = tmp.path("layered_shells.txt");
  PFS_CHECK(std::filesystem::exists(f0));
  PFS_CHECK(std::filesystem::exists(f1));
  PFS_CHECK(std::filesystem::exists(f2));
  PFS_CHECK(std::filesystem::exists(manifest));
  PFS_CHECK(!std::filesystem::exists(cfg.output_file)); // unsuffixed name unused

  // Coordinates scale with r, areas with r^2.
  const pfstest::CsvTable t0 = read_csv(f0);
  const pfstest::CsvTable t2 = read_csv(f2);
  PFS_REQUIRE(static_cast<int>(t0.rows.size()) == st.n_surface);
  PFS_REQUIRE(static_cast<int>(t2.rows.size()) == st.n_surface);
  for (int i = 0; i < st.n_surface; ++i) {
    PFS_CHECK_NEAR(t0.rows[i][0], 1.0 * st.x[i], 0.0);
    PFS_CHECK_NEAR(t2.rows[i][0], 2.0 * st.x[i], 0.0);
    PFS_CHECK_NEAR(t2.rows[i][3], 4.0 * st.areas[i], 0.0);
  }

  const std::string m = read_text(manifest);
  PFS_CHECK(m.find("layered_r000.csv") != std::string::npos);
  PFS_CHECK(m.find("layered_r001.csv") != std::string::npos);
  PFS_CHECK(m.find("layered_r002.csv") != std::string::npos);
}

PFS_TEST(output, grad_r_fallback_without_b_field) {
  pfstest::TempDir tmp;
  RunConfig cfg;
  cfg.point_count = 12;
  cfg.grid_type = "uniform";
  cfg.boundary_conds = "y43";
  cfg.output_file = tmp.path("fallback.csv");

  SimState st;
  run_latlon(cfg, st);
  run_bcs(cfg, st);
  run_output(cfg, st); // no b_field: falls back to grad_r on shell 0

  const pfstest::CsvTable t = read_csv(cfg.output_file);
  PFS_REQUIRE(static_cast<int>(t.rows.size()) == st.n_surface);
  for (int i = 0; i < st.n_surface; ++i)
    PFS_CHECK_NEAR(t.rows[i][5], st.grad_r[i], 0.0);
}

PFS_TEST(output, write_output_false_writes_nothing) {
  pfstest::TempDir tmp;
  RunConfig cfg;
  cfg.point_count = 12;
  cfg.grid_type = "uniform";
  cfg.boundary_conds = "dipole";
  cfg.write_output = false;
  cfg.output_file = tmp.path("unused.csv");

  SimState st;
  run_latlon(cfg, st);
  run_bcs(cfg, st);
  run_output(cfg, st);
  PFS_CHECK(!std::filesystem::exists(cfg.output_file));
}

PFS_TEST(output, creates_missing_parent_directories) {
  pfstest::TempDir tmp;
  RunConfig cfg;
  cfg.point_count = 12;
  cfg.grid_type = "uniform";
  cfg.boundary_conds = "dipole";
  cfg.output_file = tmp.path("nested/deeper/out.csv");

  SimState st;
  run_latlon(cfg, st);
  run_bcs(cfg, st);
  run_output(cfg, st);
  PFS_CHECK(std::filesystem::exists(cfg.output_file));
}
