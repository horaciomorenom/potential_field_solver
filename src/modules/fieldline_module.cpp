#include "modules/fieldline_module.hpp"
#include "field_eval.hpp"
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

// B is evaluated by eval_B from field_eval.hpp -- the differentiated boundary
// integral, shared with the b_field module.

// Reason a single-direction trace stopped.
enum class Stop { footpoint, open, truncated, null_point };

// Trace one direction (sign = +-1 along B) with fixed-step RK4 on
// dx/ds = sign * B/|B|. Appends vertices AFTER the seed (the caller owns the
// seed vertex); s starts at sign*ds. Returns the stop reason.
Stop trace_direction(const SimState &state, double h, double rss, double sign,
                     const std::array<double, 3> &seed, double ds, double r_end,
                     double r_max, int max_steps, double b_floor,
                     std::vector<Vertex> &out) {
  double x = seed[0], y = seed[1], z = seed[2];

  for (int step = 1; step <= max_steps; ++step) {
    double bx, by, bz;
    eval_B(state, h, rss,x, y, z, bx, by, bz);
    double bm = std::sqrt(bx * bx + by * by + bz * bz);
    if (bm < b_floor)
      return Stop::null_point;
    const double k1x = sign * bx / bm, k1y = sign * by / bm,
                 k1z = sign * bz / bm;

    eval_B(state, h, rss,x + 0.5 * ds * k1x, y + 0.5 * ds * k1y,
           z + 0.5 * ds * k1z, bx, by, bz);
    bm = std::sqrt(bx * bx + by * by + bz * bz);
    if (bm < b_floor)
      return Stop::null_point;
    const double k2x = sign * bx / bm, k2y = sign * by / bm,
                 k2z = sign * bz / bm;

    eval_B(state, h, rss,x + 0.5 * ds * k2x, y + 0.5 * ds * k2y,
           z + 0.5 * ds * k2z, bx, by, bz);
    bm = std::sqrt(bx * bx + by * by + bz * bz);
    if (bm < b_floor)
      return Stop::null_point;
    const double k3x = sign * bx / bm, k3y = sign * by / bm,
                 k3z = sign * bz / bm;

    eval_B(state, h, rss,x + ds * k3x, y + ds * k3y, z + ds * k3z, bx, by, bz);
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
    eval_B(state, h, rss,x, y, z, bx, by, bz);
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

  const double rss = cfg.source_surface_radius;

  // With a source surface the escape radius IS the source surface: above it
  // the field is purely radial by construction, so a line that reaches R_ss is
  // open in the PFSS sense and there is nothing to trace further (the kernel is
  // not even defined out there). An explicit fieldline_r_max still wins, but it
  // is clamped so the tracer cannot step outside the domain.
  double r_escape = cfg.fieldline_r_max;
  if (rss > 0.0)
    r_escape = (r_escape > 0.0 && r_escape < rss) ? r_escape : rss;

  const auto seeds = make_seeds(cfg, state, r_seed);
  std::vector<FieldLine> lines(seeds.size());

#pragma omp parallel for schedule(dynamic) default(none)                       \
    shared(seeds, lines, state, cfg, h, rss, ds, r_end, r_escape, b_floor)
  for (std::size_t i = 0; i < seeds.size(); ++i) {
    FieldLine &line = lines[i];
    line.seed = seeds[i];

    // Backward half (against B), reversed so s increases along the line,
    // then the seed vertex at s = 0, then the forward half.
    std::vector<Vertex> back;
    const Stop sb = trace_direction(state, h, rss, -1.0, seeds[i], ds, r_end,
                                    r_escape, cfg.fieldline_max_steps, b_floor,
                                    back);
    std::reverse(back.begin(), back.end());
    line.vertices = std::move(back);

    double bx, by, bz;
    eval_B(state, h, rss,seeds[i][0], seeds[i][1], seeds[i][2], bx, by, bz);
    line.vertices.push_back(
        {0.0, seeds[i][0], seeds[i][1], seeds[i][2], bx, by, bz});

    const Stop sf = trace_direction(state, h, rss, 1.0, seeds[i], ds, r_end,
                                    r_escape, cfg.fieldline_max_steps, b_floor,
                                    line.vertices);

    line.status = classify(sb, sf);
  }

  write_lines(cfg.fieldline_output_file, lines);
}
