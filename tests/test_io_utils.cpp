// ---------------------------------------------------------------------------
// io_utils.cpp: namelist parsing. Pins down defaults, the documented
// ignore-unknown-keys behaviour, bool spellings and missing-file handling.
// ---------------------------------------------------------------------------
#include "test_framework.hpp"
#include "test_helpers.hpp"
#include "io_utils.hpp"

#include <fstream>
#include <string>

using namespace pfstest;

namespace {

void write_file(const std::string &path, const std::string &body) {
  std::ofstream f(path);
  f << body;
}

} // namespace

PFS_TEST(io, parses_all_known_keys) {
  pfstest::TempDir tmp;
  const std::string nl = tmp.path("full.txt");
  write_file(nl,
             "# full namelist\n"
             "\n"
             "point_count 162\n"
             "grid_type gauss_legendre\n"
             "icos_levels 4\n"
             "boundary_conditions y43\n"
             "magnetogram_file initial_data/cr2077.gz\n"
             "interp_method conservative\n"
             "remove_monopole false\n"
             "write_output true\n"
             "output_file outputs/x.csv\n"
             "n_radial 3\n"
             "r_max 2.5\n"
             "radial_grid_type log\n"
             "source_surface_radius 2.5\n"
             "fieldline_seed_mode flux\n"
             "fieldline_n_theta 5\n"
             "fieldline_n_phi 7\n"
             "fieldline_n_seeds 33\n"
             "fieldline_r_seed 1.1\n"
             "fieldline_step 0.01\n"
             "fieldline_r_end 1.02\n"
             "fieldline_r_max 2.4\n"
             "fieldline_max_steps 500\n"
             "fieldline_output_file outputs/fl.csv\n"
             "modules latlon_grid radial_grid boundary_conds potential b_field "
             "output\n");

  const RunConfig cfg = read_namelist(nl);
  PFS_CHECK(cfg.point_count == 162);
  PFS_CHECK(cfg.grid_type == "gauss_legendre");
  PFS_CHECK(cfg.icos_levels == 4);
  PFS_CHECK(cfg.boundary_conds == "y43");
  PFS_CHECK(cfg.magnetogram_file == "initial_data/cr2077.gz");
  PFS_CHECK(cfg.interp_method == "conservative");
  PFS_CHECK(cfg.remove_monopole == false);
  PFS_CHECK(cfg.write_output == true);
  PFS_CHECK(cfg.output_file == "outputs/x.csv");
  PFS_CHECK(cfg.n_radial == 3);
  PFS_CHECK_CLOSE(cfg.r_max, 2.5, 1e-15);
  PFS_CHECK(cfg.radial_grid_type == "log");
  PFS_CHECK_CLOSE(cfg.source_surface_radius, 2.5, 1e-15);
  PFS_CHECK(cfg.fieldline_seed_mode == "flux");
  PFS_CHECK(cfg.fieldline_n_theta == 5);
  PFS_CHECK(cfg.fieldline_n_phi == 7);
  PFS_CHECK(cfg.fieldline_n_seeds == 33);
  PFS_CHECK_CLOSE(cfg.fieldline_r_seed, 1.1, 1e-15);
  PFS_CHECK_CLOSE(cfg.fieldline_step, 0.01, 1e-15);
  PFS_CHECK_CLOSE(cfg.fieldline_r_end, 1.02, 1e-15);
  PFS_CHECK_CLOSE(cfg.fieldline_r_max, 2.4, 1e-15);
  PFS_CHECK(cfg.fieldline_max_steps == 500);
  PFS_CHECK(cfg.fieldline_output_file == "outputs/fl.csv");
  PFS_REQUIRE(cfg.modules.size() == 6);
  PFS_CHECK(cfg.modules[0] == "latlon_grid");
  PFS_CHECK(cfg.modules[1] == "radial_grid");
  PFS_CHECK(cfg.modules[2] == "boundary_conds");
  PFS_CHECK(cfg.modules[3] == "potential");
  PFS_CHECK(cfg.modules[4] == "b_field");
  PFS_CHECK(cfg.modules[5] == "output");
}

PFS_TEST(io, defaults_when_keys_absent) {
  pfstest::TempDir tmp;
  const std::string nl = tmp.path("empty.txt");
  write_file(nl, "# nothing but comments\n\n");
  const RunConfig cfg = read_namelist(nl);
  PFS_CHECK(cfg.point_count == 256);
  PFS_CHECK(cfg.grid_type == "uniform");
  PFS_CHECK(cfg.icos_levels == 3);
  PFS_CHECK(cfg.boundary_conds == "dipole");
  PFS_CHECK(cfg.write_output == true);
  PFS_CHECK(cfg.output_file == "results.csv");
  PFS_CHECK(cfg.magnetogram_file.empty());
  PFS_CHECK(cfg.remove_monopole == true);
  PFS_CHECK(cfg.n_radial == 1);
  PFS_CHECK_CLOSE(cfg.r_max, 1.0, 1e-15);
  PFS_CHECK(cfg.radial_grid_type == "uniform");
  PFS_CHECK_CLOSE(cfg.source_surface_radius, 0.0, 1e-15);
  PFS_CHECK(cfg.fieldline_seed_mode == "grid");
  PFS_CHECK(cfg.fieldline_n_theta == 8);
  PFS_CHECK(cfg.fieldline_n_phi == 16);
  PFS_CHECK(cfg.fieldline_n_seeds == 128);
  PFS_CHECK_CLOSE(cfg.fieldline_r_max, 0.0, 1e-15);
  PFS_CHECK(cfg.fieldline_max_steps == 10000);
  PFS_CHECK(cfg.fieldline_output_file == "outputs/fieldlines.csv");
  PFS_CHECK(cfg.modules.empty());
}

PFS_TEST(io, unknown_keys_are_ignored) {
  pfstest::TempDir tmp;
  const std::string nl = tmp.path("unknown.txt");
  // tolerance / max_iterations / integration_method appear in several shipped
  // namelists but are not parsed; docs.md calls this out explicitly.
  write_file(nl,
             "point_count 42\n"
             "tolerance 1e-6\n"
             "max_iterations 1000\n"
             "integration_method rk4\n"
             "totally_unknown_key value\n"
             "modules output\n");
  const RunConfig cfg = read_namelist(nl);
  PFS_CHECK(cfg.point_count == 42);
  PFS_REQUIRE(cfg.modules.size() == 1);
  PFS_CHECK(cfg.modules[0] == "output");
}

PFS_TEST(io, bool_spellings) {
  pfstest::TempDir tmp;
  const std::string a = tmp.path("a.txt");
  const std::string b = tmp.path("b.txt");
  const std::string c = tmp.path("c.txt");
  const std::string d = tmp.path("d.txt");
  write_file(a, "write_output true\nremove_monopole True\n");
  write_file(b, "write_output 1\nremove_monopole false\n");
  write_file(c, "write_output 0\nremove_monopole 1\n");
  write_file(d, "write_output false\nremove_monopole yes\n");

  PFS_CHECK(read_namelist(a).write_output == true);
  PFS_CHECK(read_namelist(a).remove_monopole == true);
  PFS_CHECK(read_namelist(b).write_output == true);
  PFS_CHECK(read_namelist(b).remove_monopole == false);
  PFS_CHECK(read_namelist(c).write_output == false);
  PFS_CHECK(read_namelist(c).remove_monopole == true);
  PFS_CHECK(read_namelist(d).write_output == false);
  PFS_CHECK(read_namelist(d).remove_monopole == false); // "yes" is not accepted
}

PFS_TEST(io, repeated_key_last_wins) {
  pfstest::TempDir tmp;
  const std::string nl = tmp.path("repeated.txt");
  write_file(nl, "point_count 10\npoint_count 20\ngrid_type uniform\n");
  PFS_CHECK(read_namelist(nl).point_count == 20);
}

PFS_TEST(io, missing_file_throws) {
  PFS_CHECK_THROWS_MSG(read_namelist("/nonexistent/namelist_xyz.txt"),
                       "Cannot open namelist");
}

PFS_TEST(io, value_missing_is_not_fatal) {
  // A key with no token leaves the stream in a failed state; the parser must
  // simply move on rather than throw. (The resulting value is
  // implementation-defined for a failed extraction, so it is not pinned.)
  pfstest::TempDir tmp;
  const std::string nl = tmp.path("novalue.txt");
  write_file(nl, "point_count\ngrid_type uniform\n");
  RunConfig cfg;
  PFS_CHECK_NOTHROW(cfg = read_namelist(nl));
  PFS_CHECK(cfg.grid_type == "uniform");
}
