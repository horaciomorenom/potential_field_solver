// ---------------------------------------------------------------------------
// boundary_conds_module.cpp and exact_potential_module.cpp: the analytic
// boundary data and the closed-form ground-truth potential.
// ---------------------------------------------------------------------------
#include "test_framework.hpp"
#include "test_helpers.hpp"
#include "greens.hpp"
#include "grid3d.hpp"

#include <cmath>

using namespace pfstest;

namespace {

RunConfig base_cfg() {
  RunConfig cfg;
  cfg.point_count = 162;
  cfg.grid_type = "uniform";
  return cfg;
}

// Independent textbook source-surface multiplier, without the factored
// recurrence used inside greens.hpp:
//   M_l(r) = [R_ss^(2l+1) r^-(l+1) - r^l] / [l + (l+1) R_ss^(2l+1)]
double M_independent(int l, double r, double rss) {
  const double p = std::pow(rss, 2.0 * l + 1.0);
  return (p * std::pow(r, -(l + 1.0)) - std::pow(r, l)) /
         (l + (l + 1.0) * p);
}

} // namespace

PFS_TEST(boundary, dipole_tilted_y43_shifted_formulas) {
  const RunConfig cfg = base_cfg();

  {
    SimState st;
    run_latlon(cfg, st);
    RunConfig c = cfg;
    c.boundary_conds = "dipole";
    run_bcs(c, st);
    for (int i = 0; i < st.n_surface; ++i)
      PFS_CHECK_CLOSE(st.grad_r[i], 2.0 * st.z[i], 1e-14);
  }
  {
    SimState st;
    run_latlon(cfg, st);
    RunConfig c = cfg;
    c.boundary_conds = "tilted_dipole";
    run_bcs(c, st);
    const double ct = std::cos(M_PI / 4.0), stt = std::sin(M_PI / 4.0);
    for (int i = 0; i < st.n_surface; ++i)
      PFS_CHECK_CLOSE(st.grad_r[i], 2.0 * (ct * st.z[i] + stt * st.x[i]),
                      1e-14);
  }
  {
    SimState st;
    run_latlon(cfg, st);
    RunConfig c = cfg;
    c.boundary_conds = "y43";
    run_bcs(c, st);
    for (int i = 0; i < st.n_surface; ++i) {
      const double x = st.x[i], y = st.y[i], z = st.z[i];
      PFS_CHECK_CLOSE(st.grad_r[i], 5.0 * z * x * (x * x - 3.0 * y * y),
                      1e-14);
    }
  }
  {
    SimState st;
    run_latlon(cfg, st);
    RunConfig c = cfg;
    c.boundary_conds = "shifted_dipole";
    run_bcs(c, st);
    for (int i = 0; i < st.n_surface; ++i) {
      const double x = st.x[i], y = st.y[i], z = st.z[i];
      const double dx = x - 0.5;
      const double D2 = dx * dx + y * y + z * z;
      const double D5 = D2 * D2 * std::sqrt(D2);
      const double ref = z * (3.0 * x * dx + 3.0 * y * y - D2 + 3.0 * z * z) / D5;
      PFS_CHECK_CLOSE(st.grad_r[i], ref, 1e-13);
    }
  }
}

PFS_TEST(boundary, unknown_condition_throws) {
  RunConfig cfg = base_cfg();
  cfg.boundary_conds = "not_a_condition";
  SimState st;
  run_latlon(cfg, st);
  PFS_CHECK_THROWS_MSG(run_bcs(cfg, st), "Unknown boundary_conditions");
}

PFS_TEST(boundary, empty_state_is_a_noop) {
  RunConfig cfg = base_cfg();
  SimState st; // point_count == 0
  PFS_CHECK_NOTHROW(run_bcs(cfg, st));
  PFS_CHECK(st.grad_r.empty());
}

PFS_TEST(boundary, exact_potential_open_kernel) {
  RunConfig cfg = base_cfg();
  cfg.n_radial = 3;
  cfg.r_max = 2.5;
  cfg.radial_grid_type = "uniform";

  const char *bcs[] = {"dipole", "tilted_dipole", "y43"};
  for (const char *bc : bcs) {
    RunConfig c = cfg;
    c.boundary_conds = bc;
    SimState st;
    run_latlon(c, st);
    run_radial(c, st);
    run_exact_potential(c, st);

    const double ct = std::cos(M_PI / 4.0), stt = std::sin(M_PI / 4.0);
    for (int k = 0; k < st.n_radial; ++k) {
      const double r = st.radii[k];
      for (int i = 0; i < st.n_surface; ++i) {
        const double x = st.x[i], y = st.y[i], z = st.z[i];
        double ref = 0.0;
        if (bc[0] == 'd' && bc[1] == 'i')
          ref = z / (r * r);
        else if (bc[0] == 't')
          ref = (stt * x + ct * z) / (r * r);
        else
          ref = z * x * (x * x - 3.0 * y * y) / std::pow(r, 5.0);
        PFS_CHECK_CLOSE(st.potential[idx3(k, i, st.n_surface)], ref, 1e-13);
      }
    }
  }
}

PFS_TEST(boundary, exact_potential_shifted_dipole) {
  RunConfig cfg = base_cfg();
  cfg.boundary_conds = "shifted_dipole";
  cfg.n_radial = 3;
  cfg.r_max = 2.0;
  cfg.radial_grid_type = "uniform";
  SimState st;
  run_latlon(cfg, st);
  run_radial(cfg, st);
  run_exact_potential(cfg, st);

  for (int k = 0; k < st.n_radial; ++k) {
    const double r = st.radii[k];
    for (int i = 0; i < st.n_surface; ++i) {
      const double px = r * st.x[i] - 0.5;
      const double py = r * st.y[i];
      const double pz = r * st.z[i];
      const double D = std::sqrt(px * px + py * py + pz * pz);
      const double ref = pz / (D * D * D);
      PFS_CHECK_CLOSE(st.potential[idx3(k, i, st.n_surface)], ref, 1e-13);
    }
  }
}

PFS_TEST(boundary, exact_potential_pfss_vanishes_at_source_surface) {
  RunConfig cfg = base_cfg();
  cfg.boundary_conds = "dipole";
  cfg.n_radial = 3;
  cfg.r_max = 2.5;
  cfg.source_surface_radius = 2.5;
  SimState st;
  run_latlon(cfg, st);
  run_radial(cfg, st);
  run_exact_potential(cfg, st);

  const int N = st.n_surface;
  const int ktop = st.n_radial - 1;
  PFS_CHECK_CLOSE(st.radii[ktop], 2.5, 1e-15);

  double max_top = 0.0, max_surface = 0.0;
  for (int i = 0; i < N; ++i) {
    max_top = std::max(max_top, std::fabs(st.potential[idx3(ktop, i, N)]));
    max_surface = std::max(max_surface, std::fabs(st.potential[idx3(0, i, N)]));
  }
  PFS_CHECK_NEAR(max_top, 0.0, 1e-12);
  PFS_CHECK(max_surface > 1e-3);

  // Independent textbook multiplier check in the interior.
  for (int k = 1; k < st.n_radial; ++k) {
    const double r = st.radii[k];
    for (int i = 0; i < N; ++i) {
      const double ref = 2.0 * M_independent(1, r, 2.5) * st.z[i];
      PFS_CHECK_CLOSE(st.potential[idx3(k, i, N)], ref, 1e-12);
    }
  }
}

PFS_TEST(boundary, shifted_dipole_with_source_surface_throws) {
  RunConfig cfg = base_cfg();
  cfg.boundary_conds = "shifted_dipole";
  cfg.source_surface_radius = 2.5;
  SimState st;
  run_latlon(cfg, st);
  PFS_CHECK_THROWS_MSG(run_exact_potential(cfg, st),
                       "no closed-form solution");
}

PFS_TEST(boundary, exact_potential_unknown_bc_throws) {
  RunConfig cfg = base_cfg();
  cfg.boundary_conds = "bogus";
  SimState st;
  run_latlon(cfg, st);
  PFS_CHECK_THROWS_MSG(run_exact_potential(cfg, st), "only supports");
}
