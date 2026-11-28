// ---------------------------------------------------------------------------
// fieldline_module.cpp: seeding modes, status classification, domain bounds,
// output layout, determinism and error handling.
// ---------------------------------------------------------------------------
#include "test_framework.hpp"
#include "test_helpers.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <set>
#include <sstream>
#include <string>
#include <vector>

using namespace pfstest;

namespace {

struct LineInfo {
  int id = -1;
  std::string status;
  int n_points = 0;
};

std::vector<LineInfo> read_manifest(const std::string &path) {
  std::vector<LineInfo> out;
  std::ifstream f(path);
  if (!f.is_open())
    throw std::runtime_error("read_manifest: cannot open " + path);
  std::string line;
  while (std::getline(f, line)) {
    if (line.empty() || line[0] == '#')
      continue;
    std::istringstream ss(line);
    LineInfo li;
    ss >> li.id >> li.status >> li.n_points;
    out.push_back(li);
  }
  return out;
}

bool valid_status(const std::string &s) {
  return s == "closed" || s == "open" || s == "truncated" || s == "null";
}

RunConfig fieldline_cfg(pfstest::TempDir &tmp) {
  RunConfig cfg;
  cfg.point_count = 82; // N = 72, h = sqrt(4*pi/72) ~ 0.418
  cfg.grid_type = "uniform";
  cfg.boundary_conds = "dipole";
  cfg.fieldline_seed_mode = "grid";
  cfg.fieldline_n_theta = 4;
  cfg.fieldline_n_phi = 4;
  cfg.fieldline_max_steps = 3000;
  cfg.fieldline_output_file = tmp.path("lines.csv");
  return cfg;
}

} // namespace

PFS_TEST(fieldline, grid_seeding_count_and_statuses) {
  pfstest::TempDir tmp;
  RunConfig cfg = fieldline_cfg(tmp);
  SimState st;
  run_latlon(cfg, st);
  run_bcs(cfg, st);
  PFS_CHECK_NOTHROW(FieldlineModule().execute(cfg, st));

  const std::vector<LineInfo> lines =
      read_manifest(tmp.path("lines_lines.txt"));
  PFS_REQUIRE(lines.size() == 16); // 4 * 4 seeds
  bool any_closed = false;
  for (const LineInfo &li : lines) {
    PFS_CHECK(valid_status(li.status));
    PFS_CHECK(li.n_points >= 1);
    if (li.status == "closed")
      any_closed = true;
  }
  PFS_CHECK_MSG(any_closed, "dipole trace produced no closed field line");

  // Every line has exactly one seed vertex at s = 0, and the CSV header is
  // the documented one.
  const pfstest::CsvTable t = read_csv(cfg.fieldline_output_file);
  PFS_REQUIRE(t.header.size() == 8);
  PFS_CHECK(t.header[0] == "line_id");
  PFS_CHECK(t.header[1] == "s");
  PFS_CHECK(t.header[2] == "x");
  PFS_CHECK(t.header[5] == "bx");
  int seed_rows = 0;
  std::set<int> ids;
  for (const auto &row : t.rows) {
    ids.insert(static_cast<int>(row[0]));
    if (std::fabs(row[1]) < 1e-15)
      ++seed_rows;
  }
  PFS_CHECK(seed_rows == 16);
  PFS_CHECK(ids.size() == 16);
}

PFS_TEST(fieldline, flux_seeding_count) {
  pfstest::TempDir tmp;
  RunConfig cfg = fieldline_cfg(tmp);
  cfg.fieldline_seed_mode = "flux";
  cfg.fieldline_n_seeds = 10;
  SimState st;
  run_latlon(cfg, st);
  run_bcs(cfg, st);
  PFS_CHECK_NOTHROW(FieldlineModule().execute(cfg, st));

  const std::vector<LineInfo> lines =
      read_manifest(tmp.path("lines_lines.txt"));
  PFS_REQUIRE(lines.size() == 10);

  // Independently rank the surface points the module should have selected.
  std::vector<int> order(st.n_surface);
  for (int i = 0; i < st.n_surface; ++i)
    order[i] = i;
  std::sort(order.begin(), order.end(), [&](int a, int b) {
    return std::fabs(st.grad_r[a]) * st.areas[a] >
           std::fabs(st.grad_r[b]) * st.areas[b];
  });
  std::set<int> top10(order.begin(), order.begin() + 10);

  // Each line's seed direction must coincide with one of those points.
  const pfstest::CsvTable t = read_csv(cfg.fieldline_output_file);
  int seed_count = 0;
  for (const auto &row : t.rows) {
    if (std::fabs(row[1]) > 1e-15)
      continue;
    const double r = std::sqrt(row[2] * row[2] + row[3] * row[3] +
                               row[4] * row[4]);
    int best_i = -1;
    double best_dot = -2.0;
    for (int i = 0; i < st.n_surface; ++i) {
      const double dot =
          (row[2] / r) * st.x[i] + (row[3] / r) * st.y[i] +
          (row[4] / r) * st.z[i];
      if (dot > best_dot) {
        best_dot = dot;
        best_i = i;
      }
    }
    PFS_REQUIRE(best_i >= 0);
    PFS_CHECK_CLOSE(best_dot, 1.0, 1e-6);
    PFS_CHECK_MSG(top10.count(best_i) == 1,
                  "seed point " << best_i << " is not in the top-10 flux set");
    ++seed_count;
  }
  PFS_CHECK(seed_count == 10);
}

PFS_TEST(fieldline, pfss_escape_radius_bounds_lines) {
  pfstest::TempDir tmp;
  RunConfig cfg = fieldline_cfg(tmp);
  cfg.source_surface_radius = 2.5;
  SimState st;
  run_latlon(cfg, st);
  run_bcs(cfg, st);
  PFS_CHECK_NOTHROW(FieldlineModule().execute(cfg, st));

  const double h = std::sqrt(4.0 * M_PI / st.n_surface);
  const double ds = 0.25 * h;
  const pfstest::CsvTable t = read_csv(cfg.fieldline_output_file);
  double max_r = 0.0;
  for (const auto &row : t.rows) {
    const double r = std::sqrt(row[2] * row[2] + row[3] * row[3] +
                               row[4] * row[4]);
    max_r = std::max(max_r, r);
  }
  // The tracer stops after the step that crosses r_escape, so a vertex can
  // overshoot by at most one arc-length step.
  PFS_CHECK_MSG(max_r <= 2.5 + ds + 1e-9,
                "field line reached r=" << max_r << " beyond R_ss + ds");

  const std::vector<LineInfo> lines =
      read_manifest(tmp.path("lines_lines.txt"));
  for (const LineInfo &li : lines)
    PFS_CHECK(valid_status(li.status));
}

PFS_TEST(fieldline, pfss_escape_radius_tracks_large_rss_and_explicit_override) {
  auto max_vertex_radius = [](const std::string &csv_path) {
    const pfstest::CsvTable t = read_csv(csv_path);
    double max_r = 0.0;
    for (const auto &row : t.rows) {
      const double r = std::sqrt(row[2] * row[2] + row[3] * row[3] +
                                 row[4] * row[4]);
      max_r = std::max(max_r, r);
    }
    return max_r;
  };

  // Case 1: R_ss = 3.5 with default fieldline_r_max (0 = auto) must trace open
  // lines all the way to R_ss = 3.5 rather than truncating at 2.5.
  {
    pfstest::TempDir tmp;
    RunConfig cfg = fieldline_cfg(tmp);
    cfg.source_surface_radius = 3.5;
    SimState st;
    run_latlon(cfg, st);
    run_bcs(cfg, st);
    PFS_CHECK_NOTHROW(FieldlineModule().execute(cfg, st));

    const double ds = 0.25 * std::sqrt(4.0 * M_PI / st.n_surface);
    const double max_r = max_vertex_radius(cfg.fieldline_output_file);
    PFS_CHECK_MSG(max_r >= 3.5,
                  "open PFSS lines stopped early at r=" << max_r
                                                        << " (expected >= 3.5)");
    PFS_CHECK_MSG(max_r <= 3.5 + ds + 1e-9,
                  "field line reached r=" << max_r << " beyond R_ss + ds");
  }

  // Case 2: explicit fieldline_r_max < R_ss still wins.
  {
    pfstest::TempDir tmp;
    RunConfig cfg = fieldline_cfg(tmp);
    cfg.source_surface_radius = 3.5;
    cfg.fieldline_r_max = 2.0;
    SimState st;
    run_latlon(cfg, st);
    run_bcs(cfg, st);
    PFS_CHECK_NOTHROW(FieldlineModule().execute(cfg, st));

    const double ds = 0.25 * std::sqrt(4.0 * M_PI / st.n_surface);
    const double max_r = max_vertex_radius(cfg.fieldline_output_file);
    PFS_CHECK_MSG(max_r >= 2.0,
                  "expected open lines to reach explicit r_max=2.0, got "
                      << max_r);
    PFS_CHECK_MSG(max_r <= 2.0 + ds + 1e-9,
                  "field line reached r=" << max_r << " beyond r_max + ds");
  }

  // Case 3: explicit fieldline_r_max > R_ss is clamped to R_ss.
  {
    pfstest::TempDir tmp;
    RunConfig cfg = fieldline_cfg(tmp);
    cfg.source_surface_radius = 2.0;
    cfg.fieldline_r_max = 4.0;
    SimState st;
    run_latlon(cfg, st);
    run_bcs(cfg, st);
    PFS_CHECK_NOTHROW(FieldlineModule().execute(cfg, st));

    const double ds = 0.25 * std::sqrt(4.0 * M_PI / st.n_surface);
    const double max_r = max_vertex_radius(cfg.fieldline_output_file);
    PFS_CHECK_MSG(max_r >= 2.0,
                  "expected open lines to reach clamped R_ss=2.0, got " << max_r);
    PFS_CHECK_MSG(max_r <= 2.0 + ds + 1e-9,
                  "field line reached r=" << max_r << " beyond R_ss + ds");
  }
}

PFS_TEST(fieldline, deterministic_output) {
  pfstest::TempDir tmp;
  RunConfig cfg = fieldline_cfg(tmp);
  cfg.fieldline_output_file = tmp.path("a.csv");
  SimState st;
  run_latlon(cfg, st);
  run_bcs(cfg, st);
  FieldlineModule().execute(cfg, st);

  RunConfig cfg2 = fieldline_cfg(tmp);
  cfg2.fieldline_output_file = tmp.path("b.csv");
  SimState st2;
  run_latlon(cfg2, st2);
  run_bcs(cfg2, st2);
  FieldlineModule().execute(cfg2, st2);

  PFS_CHECK(read_text(tmp.path("a.csv")) == read_text(tmp.path("b.csv")));
  PFS_CHECK(read_text(tmp.path("a_lines.txt")) ==
            read_text(tmp.path("b_lines.txt")));
}

PFS_TEST(fieldline, error_paths) {
  pfstest::TempDir tmp;
  RunConfig cfg = fieldline_cfg(tmp);

  { // no grid
    SimState st;
    PFS_CHECK_THROWS_MSG(FieldlineModule().execute(cfg, st), "no surface grid");
  }
  { // grid but no boundary data
    SimState st;
    run_latlon(cfg, st);
    st.grad_r.clear();
    PFS_CHECK_THROWS_MSG(FieldlineModule().execute(cfg, st),
                         "grad_r not populated");
  }
  { // unknown seeding mode
    SimState st;
    run_latlon(cfg, st);
    run_bcs(cfg, st);
    RunConfig c = cfg;
    c.fieldline_seed_mode = "diagonal";
    PFS_CHECK_THROWS_MSG(FieldlineModule().execute(c, st),
                         "fieldline_seed_mode must be");
  }
  { // invalid source_surface_radius without radial_grid
    SimState st;
    run_latlon(cfg, st);
    run_bcs(cfg, st);
    RunConfig c = cfg;
    c.source_surface_radius = 0.8;
    PFS_CHECK_THROWS_MSG(FieldlineModule().execute(c, st),
                         "source_surface_radius must be > 1");
    c.source_surface_radius = 1.0;
    PFS_CHECK_THROWS_MSG(FieldlineModule().execute(c, st),
                         "source_surface_radius must be > 1");
    c.source_surface_radius = 1.05;
    PFS_CHECK_THROWS_MSG(FieldlineModule().execute(c, st), "too close to 1");
  }
}

PFS_TEST(fieldline, net_monopole_warns_but_writes) {
  pfstest::TempDir tmp;
  RunConfig cfg = fieldline_cfg(tmp);
  cfg.fieldline_max_steps = 50;
  SimState st;
  run_latlon(cfg, st);
  for (int i = 0; i < st.n_surface; ++i)
    st.grad_r[i] = 1.0; // nonzero net flux -> warning, not an error
  PFS_CHECK_NOTHROW(FieldlineModule().execute(cfg, st));
  PFS_CHECK(std::ifstream(cfg.fieldline_output_file).good());
}

PFS_TEST(fieldline, zero_field_stops_as_null_without_nans) {
  pfstest::TempDir tmp;
  RunConfig cfg = fieldline_cfg(tmp);
  cfg.fieldline_n_theta = 2;
  cfg.fieldline_n_phi = 2;
  cfg.fieldline_max_steps = 100;
  SimState st;
  run_latlon(cfg, st);
  std::fill(st.grad_r.begin(), st.grad_r.end(), 0.0);

  PFS_CHECK_NOTHROW(FieldlineModule().execute(cfg, st));

  const std::vector<LineInfo> lines =
      read_manifest(tmp.path("lines_lines.txt"));
  PFS_REQUIRE(lines.size() == 4);
  for (const LineInfo &li : lines) {
    PFS_CHECK_MSG(li.status == "null",
                  "expected null status for zero field, got " << li.status);
    PFS_CHECK_MSG(li.n_points == 1,
                  "expected immediate stop at seed (1 point), got "
                      << li.n_points);
  }

  const pfstest::CsvTable t = read_csv(cfg.fieldline_output_file);
  PFS_REQUIRE(t.rows.size() == 4);
  for (const auto &row : t.rows)
    for (double v : row)
      PFS_CHECK(std::isfinite(v));
}

PFS_TEST(fieldline, rk4_inner_overshoot_classifies_as_footpoint_not_null) {
  // With r_end very close to 1 and a step size much larger than r_end - 1,
  // RK4 trial stages step into r < 1 before the full step finishes. Those
  // lines must terminate as closed footpoints on r = 1, not spurious "null".
  pfstest::TempDir tmp;
  RunConfig cfg = fieldline_cfg(tmp);
  cfg.fieldline_n_theta = 2;
  cfg.fieldline_n_phi = 2;
  cfg.fieldline_r_seed = 1.05;
  cfg.fieldline_r_end = 1.001;
  cfg.fieldline_step = 0.08; // >> r_end - 1, forces RK4 substep into r < 1
  cfg.fieldline_max_steps = 500;
  SimState st;
  run_latlon(cfg, st);
  run_bcs(cfg, st);

  PFS_CHECK_NOTHROW(FieldlineModule().execute(cfg, st));

  const std::vector<LineInfo> lines =
      read_manifest(tmp.path("lines_lines.txt"));
  PFS_REQUIRE(lines.size() == 4);
  for (const LineInfo &li : lines) {
    PFS_CHECK_MSG(li.status == "closed",
                  "expected closed dipole line, got " << li.status);
  }

  const pfstest::CsvTable t = read_csv(cfg.fieldline_output_file);
  for (const auto &row : t.rows) {
    for (double v : row)
      PFS_CHECK(std::isfinite(v));
    const double r = std::sqrt(row[2] * row[2] + row[3] * row[3] +
                               row[4] * row[4]);
    PFS_CHECK_MSG(r >= 1.0 - 1e-12, "vertex stepped inside unit sphere: r=" << r);
  }
}

PFS_TEST(fieldline, interp_mode_matches_direct_pfss_dipole) {
  pfstest::TempDir tmp;
  RunConfig cfg = fieldline_cfg(tmp);
  cfg.point_count = 162;
  cfg.grid_type = "uniform_cos_theta";
  cfg.n_radial = 21;
  cfg.r_max = 2.5;
  cfg.radial_grid_type = "log";
  cfg.source_surface_radius = 2.5;
  cfg.fieldline_output_file = tmp.path("direct.csv");

  SimState st;
  run_latlon(cfg, st);
  run_radial(cfg, st);
  run_bcs(cfg, st);
  run_bfield(cfg, st);
  PFS_CHECK_NOTHROW(FieldlineModule().execute(cfg, st));

  RunConfig icfg = cfg;
  icfg.fieldline_eval_mode = "interp";
  icfg.fieldline_output_file = tmp.path("interp.csv");
  PFS_CHECK_NOTHROW(FieldlineModule().execute(icfg, st));

  const auto direct_lines = read_manifest(tmp.path("direct_lines.txt"));
  const auto interp_lines = read_manifest(tmp.path("interp_lines.txt"));
  PFS_REQUIRE(direct_lines.size() == interp_lines.size());
  for (std::size_t i = 0; i < direct_lines.size(); ++i) {
    PFS_CHECK(valid_status(interp_lines[i].status));
    PFS_CHECK_MSG(interp_lines[i].status == direct_lines[i].status,
                  "seed " << i << ": interp=" << interp_lines[i].status
                          << " direct=" << direct_lines[i].status);
  }

  // Error paths: interp without b_field, or unknown eval_mode.
  {
    SimState no_b;
    run_latlon(icfg, no_b);
    run_radial(icfg, no_b);
    run_bcs(icfg, no_b);
    PFS_CHECK_THROWS_MSG(FieldlineModule().execute(icfg, no_b),
                         "not populated");
  }
  {
    RunConfig bad = cfg;
    bad.fieldline_eval_mode = "magic";
    PFS_CHECK_THROWS_MSG(FieldlineModule().execute(bad, st),
                         "fieldline_eval_mode must be");
  }
}
