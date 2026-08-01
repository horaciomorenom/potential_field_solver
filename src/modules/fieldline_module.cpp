#include "modules/fieldline_module.hpp"
#include "greens.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

// One polyline vertex: arc length from the seed (negative on the backward
// half) and position + field there.
struct Vertex {
  double s, x, y, z, bx, by, bz;
};

struct FieldLine {
  std::vector<Vertex> vertices;
  std::array<double, 3> seed;
  std::string status; // closed | open | truncated | null
};

// ---------------------------------------------------------------------------
// B(x_t) = -1/(4*pi) sum_j grad_r[j] grad_t G(x_j, x_t) areas[j].
//
// In the near band r_t - 1 < h the same locally-constant-density subtraction
// as the potential solve is applied, anchored at the nearest source i*
// (argmin R, found inside the same O(N) loop) and using the exact vector
// moment integral grad_t G dS = -(4*pi/r_t^3) x_t from greens.hpp:
//
//   sum_{j != i*} (g_j - g_i*) gradG_j A_j  +  g_i* * moment
//
// The j = i* term of the subtracted sum is identically zero, so removing the
// accumulated i* contribution afterwards cancels it exactly in floating point.
// ---------------------------------------------------------------------------
void eval_B(const SimState &state, double h, double xt, double yt, double zt,
            double &Bx, double &By, double &Bz) {
  const int N = state.n_surface;
  const double rt = std::sqrt(xt * xt + yt * yt + zt * zt);

  // The kernel is only valid for r_t > 1; a stage point at or below the
  // surface (possible only with hand-tuned step/termination radii) returns
  // B = 0, which the tracer reports as a null termination instead of NaNs.
  if (rt <= 1.0) {
    Bx = By = Bz = 0.0;
    return;
  }

  const bool subtract = use_subtraction(rt, h);

  double sx = 0, sy = 0, sz = 0; // sum_j g_j gradG_j A_j
  double kx = 0, ky = 0, kz = 0; // sum_j gradG_j A_j (near band only)
  int istar = -1;
  double R2min = std::numeric_limits<double>::infinity();
  double ax_star = 0, ay_star = 0, az_star = 0; // gradG_{i*} A_{i*}

  for (int j = 0; j < N; ++j) {
    double gx, gy, gz;
    green_function_gradient(state.x[j], state.y[j], state.z[j], xt, yt, zt, gx,
                            gy, gz);
    const double A = state.areas[j];
    sx += state.grad_r[j] * gx * A;
    sy += state.grad_r[j] * gy * A;
    sz += state.grad_r[j] * gz * A;

    if (subtract) {
      kx += gx * A;
      ky += gy * A;
      kz += gz * A;
      const double dx = xt - state.x[j];
      const double dy = yt - state.y[j];
      const double dz = zt - state.z[j];
      const double R2 = dx * dx + dy * dy + dz * dz;
      if (R2 < R2min) {
        R2min = R2;
        istar = j;
        ax_star = gx * A;
        ay_star = gy * A;
        az_star = gz * A;
      }
    }
  }

  if (subtract) {
    const double g0 = state.grad_r[istar];
    // Remove i* from both sums (exact cancellation of the near-singular term),
    // then add the locally constant density evaluated with the exact moment.
    sx -= g0 * ax_star;
    sy -= g0 * ay_star;
    sz -= g0 * az_star;
    kx -= ax_star;
    ky -= ay_star;
    kz -= az_star;
    const double m = -4.0 * M_PI / (rt * rt * rt);
    sx += g0 * (m * xt - kx);
    sy += g0 * (m * yt - ky);
    sz += g0 * (m * zt - kz);
  }

  const double inv4pi = 1.0 / (4.0 * M_PI);
  Bx = -inv4pi * sx;
  By = -inv4pi * sy;
  Bz = -inv4pi * sz;
}

// Reason a single-direction trace stopped.
enum class Stop { footpoint, open, truncated, null_point };

// Trace one direction (sign = +-1 along B) with fixed-step RK4 on
// dx/ds = sign * B/|B|. Appends vertices AFTER the seed (the caller owns the
// seed vertex); s starts at sign*ds. Returns the stop reason.
Stop trace_direction(const SimState &state, double h, double sign,
                     const std::array<double, 3> &seed, double ds, double r_end,
                     double r_max, int max_steps, double b_floor,
                     std::vector<Vertex> &out) {
  double x = seed[0], y = seed[1], z = seed[2];

  for (int step = 1; step <= max_steps; ++step) {
    double bx, by, bz;
    eval_B(state, h, x, y, z, bx, by, bz);
    double bm = std::sqrt(bx * bx + by * by + bz * bz);
    if (bm < b_floor)
      return Stop::null_point;
    const double k1x = sign * bx / bm, k1y = sign * by / bm,
                 k1z = sign * bz / bm;

    eval_B(state, h, x + 0.5 * ds * k1x, y + 0.5 * ds * k1y,
           z + 0.5 * ds * k1z, bx, by, bz);
    bm = std::sqrt(bx * bx + by * by + bz * bz);
    if (bm < b_floor)
      return Stop::null_point;
    const double k2x = sign * bx / bm, k2y = sign * by / bm,
                 k2z = sign * bz / bm;

    eval_B(state, h, x + 0.5 * ds * k2x, y + 0.5 * ds * k2y,
           z + 0.5 * ds * k2z, bx, by, bz);
    bm = std::sqrt(bx * bx + by * by + bz * bz);
    if (bm < b_floor)
      return Stop::null_point;
    const double k3x = sign * bx / bm, k3y = sign * by / bm,
                 k3z = sign * bz / bm;

    eval_B(state, h, x + ds * k3x, y + ds * k3y, z + ds * k3z, bx, by, bz);
    bm = std::sqrt(bx * bx + by * by + bz * bz);
    if (bm < b_floor)
      return Stop::null_point;
    const double k4x = sign * bx / bm, k4y = sign * by / bm,
                 k4z = sign * bz / bm;

    x += (ds / 6.0) * (k1x + 2 * k2x + 2 * k3x + k4x);
    y += (ds / 6.0) * (k1y + 2 * k2y + 2 * k3y + k4y);
    z += (ds / 6.0) * (k1z + 2 * k2z + 2 * k3z + k4z);

    // Store the field at the accepted vertex (one extra evaluation per step;
    // reusing k1 of the NEXT step would save it but tangles the loop).
    eval_B(state, h, x, y, z, bx, by, bz);
    out.push_back({sign * step * ds, x, y, z, bx, by, bz});

    const double r = std::sqrt(x * x + y * y + z * z);
    if (r < r_end)
      return Stop::footpoint;
    if (r > r_max)
      return Stop::open;
  }
  return Stop::truncated;
}

std::string classify(Stop backward, Stop forward) {
  if (backward == Stop::footpoint && forward == Stop::footpoint)
    return "closed";
  if (backward == Stop::open || forward == Stop::open)
    return "open";
  if (backward == Stop::null_point || forward == Stop::null_point)
    return "null";
  return "truncated";
}

std::vector<std::array<double, 3>> make_seeds(const RunConfig &cfg,
                                              const SimState &state,
                                              double r_seed) {
  std::vector<std::array<double, 3>> seeds;

  if (cfg.fieldline_seed_mode == "grid") {
    // Cell-centred in colatitude so no seed sits exactly on a pole.
    for (int i = 0; i < cfg.fieldline_n_theta; ++i) {
      const double theta = M_PI * (i + 0.5) / cfg.fieldline_n_theta;
      for (int k = 0; k < cfg.fieldline_n_phi; ++k) {
        const double phi = 2.0 * M_PI * k / cfg.fieldline_n_phi;
        seeds.push_back({r_seed * std::sin(theta) * std::cos(phi),
                         r_seed * std::sin(theta) * std::sin(phi),
                         r_seed * std::cos(theta)});
      }
    }
    return seeds;
  }

  if (cfg.fieldline_seed_mode == "flux") {
    // Seed above the strongest-flux surface points, |B_r| * area descending.
    std::vector<int> order(state.n_surface);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int a, int b) {
      return std::abs(state.grad_r[a]) * state.areas[a] >
             std::abs(state.grad_r[b]) * state.areas[b];
    });
    const int n = std::min<int>(cfg.fieldline_n_seeds, state.n_surface);
    for (int i = 0; i < n; ++i) {
      const int j = order[i];
      seeds.push_back(
          {r_seed * state.x[j], r_seed * state.y[j], r_seed * state.z[j]});
    }
    return seeds;
  }

  throw std::runtime_error("fieldline_seed_mode must be grid or flux, got: " +
                           cfg.fieldline_seed_mode);
}

void write_lines(const std::string &path,
                 const std::vector<FieldLine> &lines) {
  const std::filesystem::path out(path);
  const auto parent = out.parent_path();
  if (!parent.empty())
    std::filesystem::create_directories(parent);

  std::ofstream f(path);
  if (!f.is_open())
    throw std::runtime_error("Cannot open fieldline output file: " + path);
  f << std::scientific
    << std::setprecision(std::numeric_limits<double>::max_digits10);
  f << "line_id,s,x,y,z,bx,by,bz\n";
  for (std::size_t id = 0; id < lines.size(); ++id)
    for (const Vertex &v : lines[id].vertices)
      f << id << "," << v.s << "," << v.x << "," << v.y << "," << v.z << ","
        << v.bx << "," << v.by << "," << v.bz << "\n";

  // Per-line manifest, mirroring the _shells.txt pattern of output_module.
  const std::string manifest_path =
      (parent / out.stem()).string() + "_lines.txt";
  std::ofstream m(manifest_path);
  if (!m.is_open())
    throw std::runtime_error("Cannot open fieldline manifest: " +
                             manifest_path);
  m << "# line_id  status  n_points  seed_x  seed_y  seed_z\n"
    << std::scientific
    << std::setprecision(std::numeric_limits<double>::max_digits10);
  for (std::size_t id = 0; id < lines.size(); ++id)
    m << id << " " << lines[id].status << " " << lines[id].vertices.size()
      << " " << lines[id].seed[0] << " " << lines[id].seed[1] << " "
      << lines[id].seed[2] << "\n";

  std::cout << lines.size() << " field lines written to " << path
            << " (manifest: " << manifest_path << ")\n";
}

} // namespace

void FieldlineModule::execute(const RunConfig &cfg, SimState &state) {
  const int N = state.n_surface;
  if (N == 0)
    throw std::runtime_error(
        "fieldline_trace: no surface grid; run latlon_grid or icos_grid "
        "first");
  if (state.z.empty())
    throw std::runtime_error("fieldline_trace: grid has no z coordinates");
  if (static_cast<int>(state.grad_r.size()) != N)
    throw std::runtime_error(
        "fieldline_trace: grad_r not populated; run boundary_conds or the "
        "magnetogram modules first");

  // Net monopole flux cannot be represented by the exterior kernel and makes
  // every line spuriously open; warn rather than fail.
  double flux = 0.0, btot = 0.0, bmax = 0.0;
  for (int j = 0; j < N; ++j) {
    flux += state.grad_r[j] * state.areas[j];
    btot += state.areas[j];
    bmax = std::max(bmax, std::abs(state.grad_r[j]));
  }
  if (std::abs(flux / btot) > 1e-10 * bmax)
    std::cout << "\n[fieldline_trace] warning: net monopole flux "
              << flux / btot
              << " in boundary data; consider remove_monopole true\n";

  // Auto scales from the mean surface point spacing (see structs.hpp).
  const double h = std::sqrt(4.0 * M_PI / N);
  const double r_seed =
      cfg.fieldline_r_seed > 0.0 ? cfg.fieldline_r_seed : 1.0 + h;
  const double ds = cfg.fieldline_step > 0.0 ? cfg.fieldline_step : 0.25 * h;
  const double r_end =
      cfg.fieldline_r_end > 0.0 ? cfg.fieldline_r_end : 1.0 + 0.5 * h;
  const double b_floor = 1e-14 * bmax;

  const auto seeds = make_seeds(cfg, state, r_seed);
  std::vector<FieldLine> lines(seeds.size());

#pragma omp parallel for schedule(dynamic) default(none)                       \
    shared(seeds, lines, state, cfg, h, ds, r_end, b_floor)
  for (std::size_t i = 0; i < seeds.size(); ++i) {
    FieldLine &line = lines[i];
    line.seed = seeds[i];

    // Backward half (against B), reversed so s increases along the line,
    // then the seed vertex at s = 0, then the forward half.
    std::vector<Vertex> back;
    const Stop sb = trace_direction(state, h, -1.0, seeds[i], ds, r_end,
                                    cfg.fieldline_r_max,
                                    cfg.fieldline_max_steps, b_floor, back);
    std::reverse(back.begin(), back.end());
    line.vertices = std::move(back);

    double bx, by, bz;
    eval_B(state, h, seeds[i][0], seeds[i][1], seeds[i][2], bx, by, bz);
    line.vertices.push_back(
        {0.0, seeds[i][0], seeds[i][1], seeds[i][2], bx, by, bz});

    const Stop sf = trace_direction(state, h, 1.0, seeds[i], ds, r_end,
                                    cfg.fieldline_r_max,
                                    cfg.fieldline_max_steps, b_floor,
                                    line.vertices);

    line.status = classify(sb, sf);
  }

  write_lines(cfg.fieldline_output_file, lines);
}
