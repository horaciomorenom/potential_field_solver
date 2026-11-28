#include "modules/fieldline_module.hpp"
#include "field_eval.hpp"
#include "grid3d.hpp"
#include "pfss_validation.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <chrono>
#include <sstream>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <omp.h>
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
  std::string backward, forward;
  std::string status; // closed | open | truncated | null
};

// B is evaluated by eval_B from field_eval.hpp -- the differentiated boundary
// integral, shared with the b_field module.

// Evaluate B inside the valid tracing domain [1, R_ss]. Above a PFSS source
// surface (rss > 0 && r > rss) the field is purely radial with B ~ (R_ss/r)^2,
// so evaluate at r = R_ss and scale rather than invoking the PFSS kernel
// outside its domain of validity.
void eval_B_clamped_outer(const SimState &state, double rss, double x, double y,
                          double z, double &bx, double &by, double &bz) {
  if (rss > 0.0) {
    const double r = std::sqrt(x * x + y * y + z * z);
    if (r > rss) {
      const double scale = rss / r;
      eval_B(state, rss, x * scale, y * scale, z * scale, bx, by, bz);
      const double f = scale * scale;
      bx *= f;
      by *= f;
      bz *= f;
      return;
    }
  }
  eval_B(state, rss, x, y, z, bx, by, bz);
}

// 3-D trilinear interpolator over a precomputed (radial x lat-lon) b_field
// mesh: O(log n_radial + log n_theta) per evaluation instead of O(N_surface).
struct VolumeFieldInterpolator {
  const SimState *state = nullptr;
  double rss = 0.0;
  int ntheta = 0;
  int nphi = 0;
  double phi0 = 0.0;
  double dphi = 0.0;
  std::vector<double> z_rows; // descending north-to-south

  void init(const SimState &st, double source_surface_radius) {
    state = &st;
    rss = source_surface_radius;
    const int N = st.n_surface;
    const std::size_t n_tot =
        static_cast<std::size_t>(st.n_radial) * static_cast<std::size_t>(N);
    if (st.n_radial < 2 || st.radii.size() < static_cast<std::size_t>(st.n_radial))
      throw std::runtime_error(
          "fieldline_trace (interp): requires n_radial >= 2; run radial_grid "
          "and b_field first");
    if (st.b_r.size() < n_tot || st.b_theta.size() < n_tot ||
        st.b_phi.size() < n_tot)
      throw std::runtime_error(
          "fieldline_trace (interp): 3-D b_r/b_theta/b_phi not populated; run "
          "b_field before fieldline_trace");

    // Detect separable lat-lon layout (nphi leading points share z[0]).
    int np = 1;
    while (np < N && std::abs(st.z[np] - st.z[0]) <= 1e-12)
      ++np;
    if (np < 2 || (N % np) != 0)
      throw std::runtime_error(
          "fieldline_trace (interp): requires a separable lat-lon surface grid");
    nphi = np;
    ntheta = N / nphi;
    dphi = 2.0 * M_PI / nphi;

    z_rows.resize(ntheta);
    bool found_phi0 = false;
    for (int i = 0; i < ntheta; ++i) {
      const int base = i * nphi;
      z_rows[i] = st.z[base];
      if (i > 0 && z_rows[i] >= z_rows[i - 1])
        throw std::runtime_error(
            "fieldline_trace (interp): surface rows must be strictly descending in z");
      if (!found_phi0) {
        const double rxy = std::sqrt(st.x[base] * st.x[base] +
                                     st.y[base] * st.y[base]);
        if (rxy > 1e-9) {
          phi0 = std::atan2(st.y[base], st.x[base]);
          if (phi0 < 0.0)
            phi0 += 2.0 * M_PI;
          found_phi0 = true;
        }
      }
    }
    if (!found_phi0)
      throw std::runtime_error(
          "fieldline_trace (interp): could not determine longitude origin");
  }

  void operator()(double x, double y, double z, double &bx, double &by,
                  double &bz) const {
    const double r = std::sqrt(x * x + y * y + z * z);
    if (r < state->radii.front() - 1e-6) {
      bx = by = bz = 0.0;
      return;
    }

    double r_eval = r;
    double outer_scale = 1.0;
    if (rss > 0.0 && r > rss) {
      const double s = rss / r;
      r_eval = rss;
      outer_scale = s * s;
    } else if (r_eval > state->radii.back()) {
      r_eval = state->radii.back();
    }

    // Radial bracket in state->radii (ascending).
    const auto &rad = state->radii;
    int k0 = 0, k1 = 0;
    double wr = 0.0;
    if (r_eval <= rad.front()) {
      k0 = k1 = 0;
    } else if (r_eval >= rad.back()) {
      k0 = k1 = state->n_radial - 1;
    } else {
      auto it = std::upper_bound(rad.begin(), rad.end(), r_eval);
      k1 = static_cast<int>(it - rad.begin());
      k0 = k1 - 1;
      wr = (r_eval - rad[k0]) / (rad[k1] - rad[k0]);
    }

    // Colatitude (mu = z/r) bracket in z_rows (descending).
    const double mu = std::max(-1.0, std::min(1.0, z / r));
    int i0 = 0, i1 = 0;
    double wi = 0.0;
    if (mu >= z_rows.front()) {
      i0 = i1 = 0;
    } else if (mu <= z_rows.back()) {
      i0 = i1 = ntheta - 1;
    } else {
      auto it = std::upper_bound(z_rows.begin(), z_rows.end(), mu,
                                 std::greater<double>());
      i1 = static_cast<int>(it - z_rows.begin());
      i0 = i1 - 1;
      wi = (z_rows[i0] - mu) / (z_rows[i0] - z_rows[i1]);
    }

    // Periodic longitude bracket.
    double phi = std::atan2(y, x);
    if (phi < 0.0)
      phi += 2.0 * M_PI;
    double fj = (phi - phi0) / dphi;
    int j0 = static_cast<int>(std::floor(fj));
    const double wj = fj - j0;
    j0 = ((j0 % nphi) + nphi) % nphi;
    const int j1 = (j0 + 1) % nphi;

    const int N = state->n_surface;
    const int p00 = i0 * nphi + j0, p01 = i0 * nphi + j1;
    const int p10 = i1 * nphi + j0, p11 = i1 * nphi + j1;

    auto trilerp = [&](const std::vector<double> &arr) {
      const double c00 =
          (1.0 - wj) * arr[idx3(k0, p00, N)] + wj * arr[idx3(k0, p01, N)];
      const double c01 =
          (1.0 - wj) * arr[idx3(k0, p10, N)] + wj * arr[idx3(k0, p11, N)];
      const double c0 = (1.0 - wi) * c00 + wi * c01;

      const double c10 =
          (1.0 - wj) * arr[idx3(k1, p00, N)] + wj * arr[idx3(k1, p01, N)];
      const double c11 =
          (1.0 - wj) * arr[idx3(k1, p10, N)] + wj * arr[idx3(k1, p11, N)];
      const double c1 = (1.0 - wi) * c10 + wi * c11;

      return ((1.0 - wr) * c0 + wr * c1) * outer_scale;
    };

    const double br = trilerp(state->b_r);
    const double bt = trilerp(state->b_theta);
    const double bp = trilerp(state->b_phi);

    // Project spherical (br, bt, bp) to Cartesian at (x, y, z).
    const double cos_t = mu;
    const double sin_t = std::sqrt(std::max(0.0, 1.0 - cos_t * cos_t));
    const double rxy = r * sin_t;
    const double cos_p = (rxy > 0.0) ? x / rxy : 1.0;
    const double sin_p = (rxy > 0.0) ? y / rxy : 0.0;

    bx = br * (sin_t * cos_p) + bt * (cos_t * cos_p) - bp * sin_p;
    by = br * (sin_t * sin_p) + bt * (cos_t * sin_p) + bp * cos_p;
    bz = br * cos_t - bt * sin_t;
  }
};

// Project an inward step from (x, y, z) (r >= 1) along unit tangent (kx, ky, kz)
// onto the unit sphere when an RK4 substep overshoots into r < 1, avoiding a
// spurious null_point stop inside the source surface.
template <typename EvalFn>
void append_surface_hit(const EvalFn &eval_fn, double sign, int step, double ds,
                        double x, double y, double z, double kx, double ky,
                        double kz, std::vector<Vertex> &out) {
  const double b = x * kx + y * ky + z * kz;
  const double c = x * x + y * y + z * z - 1.0;
  const double disc = b * b - c;
  double t = 0.0;
  if (disc >= 0.0) {
    const double s = std::sqrt(disc);
    const double t1 = -b - s;
    const double t2 = -b + s;
    if (t1 >= 0.0 && t1 <= ds)
      t = t1;
    else if (t2 >= 0.0 && t2 <= ds)
      t = t2;
  }
  double hx = x + t * kx, hy = y + t * ky, hz = z + t * kz;
  const double hr = std::sqrt(hx * hx + hy * hy + hz * hz);
  if (hr > 0.0) {
    hx /= hr;
    hy /= hr;
    hz /= hr;
  }
  double bx, by, bz;
  eval_fn(hx, hy, hz, bx, by, bz);
  out.push_back({sign * ((step - 1) * ds + t), hx, hy, hz, bx, by, bz});
}

// Reason a single-direction trace stopped.
enum class Stop { footpoint, open, truncated, null_point };

// Trace one direction (sign = +-1 along B) with fixed-step RK4 on
// dx/ds = sign * B/|B|. Appends vertices AFTER the seed (the caller owns the
// seed vertex and passes its already-evaluated field bx0/by0/bz0 so step 1 and
// every subsequent step reuse the previous vertex's B as k1: 4 evals/step).
template <typename EvalFn>
Stop trace_direction(const EvalFn &eval_fn, double sign,
                     const std::array<double, 3> &seed, double bx0, double by0,
                     double bz0, double ds, double r_end, double r_max,
                     int max_steps, double b_floor, std::vector<Vertex> &out) {
  double x = seed[0], y = seed[1], z = seed[2];
  double bx = bx0, by = by0, bz = bz0;

  for (int step = 1; step <= max_steps; ++step) {
    double bm = std::sqrt(bx * bx + by * by + bz * bz);
    if (!(bm > b_floor))
      return Stop::null_point;
    const double k1x = sign * bx / bm, k1y = sign * by / bm,
                 k1z = sign * bz / bm;

    const double x2 = x + 0.5 * ds * k1x;
    const double y2 = y + 0.5 * ds * k1y;
    const double z2 = z + 0.5 * ds * k1z;
    if (x2 * x2 + y2 * y2 + z2 * z2 < 1.0) {
      append_surface_hit(eval_fn, sign, step, ds, x, y, z, k1x, k1y, k1z, out);
      return Stop::footpoint;
    }
    eval_fn(x2, y2, z2, bx, by, bz);
    bm = std::sqrt(bx * bx + by * by + bz * bz);
    if (!(bm > b_floor))
      return Stop::null_point;
    const double k2x = sign * bx / bm, k2y = sign * by / bm,
                 k2z = sign * bz / bm;

    const double x3 = x + 0.5 * ds * k2x;
    const double y3 = y + 0.5 * ds * k2y;
    const double z3 = z + 0.5 * ds * k2z;
    if (x3 * x3 + y3 * y3 + z3 * z3 < 1.0) {
      append_surface_hit(eval_fn, sign, step, ds, x, y, z, k1x, k1y, k1z, out);
      return Stop::footpoint;
    }
    eval_fn(x3, y3, z3, bx, by, bz);
    bm = std::sqrt(bx * bx + by * by + bz * bz);
    if (!(bm > b_floor))
      return Stop::null_point;
    const double k3x = sign * bx / bm, k3y = sign * by / bm,
                 k3z = sign * bz / bm;

    const double x4 = x + ds * k3x;
    const double y4 = y + ds * k3y;
    const double z4 = z + ds * k3z;
    if (x4 * x4 + y4 * y4 + z4 * z4 < 1.0) {
      append_surface_hit(eval_fn, sign, step, ds, x, y, z, k1x, k1y, k1z, out);
      return Stop::footpoint;
    }
    eval_fn(x4, y4, z4, bx, by, bz);
    bm = std::sqrt(bx * bx + by * by + bz * bz);
    if (!(bm > b_floor))
      return Stop::null_point;
    const double k4x = sign * bx / bm, k4y = sign * by / bm,
                 k4z = sign * bz / bm;

    const double nx = x + (ds / 6.0) * (k1x + 2 * k2x + 2 * k3x + k4x);
    const double ny = y + (ds / 6.0) * (k1y + 2 * k2y + 2 * k3y + k4y);
    const double nz = z + (ds / 6.0) * (k1z + 2 * k2z + 2 * k3z + k4z);
    const double r = std::sqrt(nx * nx + ny * ny + nz * nz);
    if (r < 1.0) {
      append_surface_hit(eval_fn, sign, step, ds, x, y, z, k1x, k1y, k1z, out);
      return Stop::footpoint;
    }

    x = nx;
    y = ny;
    z = nz;

    // Evaluate B at the accepted vertex once; stored in out and reused as k1
    // of the next step.
    eval_fn(x, y, z, bx, by, bz);
    out.push_back({sign * step * ds, x, y, z, bx, by, bz});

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

  if (cfg.fieldline_seed_mode == "file") {
    std::ifstream f(cfg.fieldline_seed_file);
    if (!f) throw std::runtime_error("Cannot open seed CSV: " + cfg.fieldline_seed_file);
    std::string row;
    std::size_t number = 0;
    while (std::getline(f, row)) {
      ++number;
      if (number == 1 && row == "x,y,z") continue;
      if (row.empty()) continue;
      std::replace(row.begin(), row.end(), ',', ' ');
      std::istringstream in(row);
      std::array<double, 3> seed;
      std::string extra;
      if (!(in >> seed[0] >> seed[1] >> seed[2]) || (in >> extra))
        throw std::runtime_error("Invalid seed CSV row " + std::to_string(number));
      double r2 = 0;
      for (double x : seed) {
        if (!std::isfinite(x)) throw std::runtime_error("Nonfinite seed");
        r2 += x*x;
      }
      if (r2 <= 1.0 || (cfg.source_surface_radius > 0 &&
          r2 >= cfg.source_surface_radius*cfg.source_surface_radius))
        throw std::runtime_error("Seed outside tracing domain");
      seeds.push_back(seed);
    }
    if (seeds.empty()) throw std::runtime_error("Empty seed CSV");
    return seeds;
  }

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

  throw std::runtime_error("fieldline_seed_mode must be grid, flux or file, got: " +
                           cfg.fieldline_seed_mode);
}

void write_lines(const std::string &path,
                 const std::vector<FieldLine> &lines, std::size_t offset = 0) {
  const std::filesystem::path out(path);
  const auto parent = out.parent_path();
  if (!parent.empty())
    std::filesystem::create_directories(parent);

  std::ofstream f(path, offset == 0 ? std::ios::out : std::ios::app);
  if (!f.is_open())
    throw std::runtime_error("Cannot open fieldline output file: " + path);
  f << std::scientific
    << std::setprecision(std::numeric_limits<double>::max_digits10);
  if (offset == 0) f << "line_id,s,x,y,z,bx,by,bz\n";
  for (std::size_t id = 0; id < lines.size(); ++id)
    for (const Vertex &v : lines[id].vertices)
      f << id + offset << "," << v.s << "," << v.x << "," << v.y << "," << v.z << ","
        << v.bx << "," << v.by << "," << v.bz << "\n";

  // Per-line manifest, mirroring the _shells.txt pattern of output_module.
  const std::string manifest_path =
      (parent / out.stem()).string() + "_lines.txt";
  std::ofstream m(manifest_path, offset == 0 ? std::ios::out : std::ios::app);
  if (!m.is_open())
    throw std::runtime_error("Cannot open fieldline manifest: " +
                             manifest_path);
  if (offset == 0) m << "# line_id  status  n_points  seed_x  seed_y  seed_z\n";
  m << std::scientific
    << std::setprecision(std::numeric_limits<double>::max_digits10);
  for (std::size_t id = 0; id < lines.size(); ++id)
    m << id + offset << " " << lines[id].status << " " << lines[id].vertices.size()
      << " " << lines[id].seed[0] << " " << lines[id].seed[1] << " "
      << lines[id].seed[2] << "\n";

  std::cout << lines.size() << " field lines written to " << path
            << " (manifest: " << manifest_path << ")\n";
}


const char *stop_name(Stop s) {
  switch (s) {
  case Stop::footpoint: return "footpoint";
  case Stop::open: return "open";
  case Stop::truncated: return "truncated";
  case Stop::null_point: return "null";
  }
  return "unknown";
}

template <typename EvalFn>
FieldLine trace_one(const EvalFn &eval_fn, const RunConfig &cfg,
                    const std::array<double, 3> &seed, double ds, double r_end,
                    double r_escape, double b_floor) {
    FieldLine line;
    line.seed = seed;

    // Evaluate B at the seed once; reused as k1 for both backward and forward
    // traces and stored in the s = 0 vertex.
    double bx0, by0, bz0;
    eval_fn(seed[0], seed[1], seed[2], bx0, by0, bz0);

    // Backward half (against B), reversed so s increases along the line,
    // then the seed vertex at s = 0, then the forward half.
    std::vector<Vertex> back;
    const Stop sb = trace_direction(eval_fn, -1.0, seed, bx0, by0, bz0, ds,
                                    r_end, r_escape, cfg.fieldline_max_steps,
                                    b_floor, back);
    std::reverse(back.begin(), back.end());
    line.vertices = std::move(back);

    line.vertices.push_back(
        {0.0, seed[0], seed[1], seed[2], bx0, by0, bz0});

    const Stop sf = trace_direction(eval_fn, 1.0, seed, bx0, by0, bz0, ds,
                                    r_end, r_escape, cfg.fieldline_max_steps,
                                    b_floor, line.vertices);

    line.status = classify(sb, sf);
    line.backward = stop_name(sb);
    line.forward = stop_name(sf);
    return line;
}

using Clock = std::chrono::steady_clock;
double seconds(Clock::time_point start) {
  return std::chrono::duration<double>(Clock::now()-start).count();
}

} // namespace

void FieldlineModule::execute(const RunConfig &cfg, SimState &state) {
  const auto prep_start = Clock::now();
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
  if (btot > 0.0 && std::abs(flux / btot) > 1e-10 * bmax)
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
  validate_source_surface(rss, 1.0, "fieldline_trace");

  // With a source surface the escape radius defaults to R_ss: above it the
  // field is purely radial by construction, so a line that reaches R_ss is
  // open in the PFSS sense and there is nothing to trace further (the kernel is
  // not even defined out there). An explicit fieldline_r_max (> 0) still wins,
  // but is clamped to R_ss so the tracer cannot step outside the domain.
  // Without a source surface, 0 (auto) defaults to 2.5.
  double r_escape = (cfg.fieldline_r_max > 0.0)
                        ? cfg.fieldline_r_max
                        : (rss > 0.0 ? rss : 2.5);
  if (rss > 0.0 && r_escape > rss)
    r_escape = rss;


  const bool use_interp = (cfg.fieldline_eval_mode == "interp");
  if (!use_interp && cfg.fieldline_eval_mode != "direct")
    throw std::runtime_error(
        "fieldline_eval_mode must be direct or interp, got: " +
        cfg.fieldline_eval_mode);

  VolumeFieldInterpolator interp;
  if (use_interp)
    interp.init(state, rss);

  if (cfg.fieldline_batch_size < 0) throw std::runtime_error("Negative batch size");
  const double preparation = seconds(prep_start);
  const auto seed_start = Clock::now();
  const auto seeds = make_seeds(cfg, state, r_seed);
  const double seed_setup = seconds(seed_start);
  const std::size_t batch = cfg.fieldline_batch_size > 0 ?
      static_cast<std::size_t>(cfg.fieldline_batch_size) : seeds.size();
  std::ofstream metrics, diagnostics;
  if (!cfg.fieldline_metrics_file.empty()) {
    metrics.open(cfg.fieldline_metrics_file, std::ios::app);
    if (!metrics) throw std::runtime_error("Cannot open tracer metrics");
    metrics << std::setprecision(17);
  }
  if (!cfg.fieldline_diagnostics_file.empty()) {
    diagnostics.open(cfg.fieldline_diagnostics_file);
    if (!diagnostics) throw std::runtime_error("Cannot open tracer diagnostics");
    diagnostics << "seed_id,status,backward,forward,n_points,finite,x0,y0,z0,x1,y1,z1\n"
                << std::setprecision(17);
  }
  double integration = 0, conversion = 0, serialization = 0;
  std::vector<FieldLine> representative;
  auto direct_eval = [&](double x, double y, double z, double &bx, double &by,
                         double &bz) {
    eval_B_clamped_outer(state, rss, x, y, z, bx, by, bz);
  };
  for (std::size_t begin = 0; begin < seeds.size(); begin += batch) {
    const std::size_t end = std::min(begin + batch, seeds.size());
    std::vector<FieldLine> lines(end-begin);
    const auto integration_start = Clock::now();
    if (use_interp) {
#pragma omp parallel for schedule(dynamic) default(none)                       \
    shared(seeds, lines, interp, cfg, ds, r_end, r_escape, b_floor, begin, end)
      for (std::size_t i = begin; i < end; ++i)
        lines[i - begin] = trace_one(interp, cfg, seeds[i], ds, r_end,
                                     r_escape, b_floor);
    } else {
#pragma omp parallel for schedule(dynamic) default(none)                       \
    shared(seeds, lines, direct_eval, cfg, ds, r_end, r_escape, b_floor, begin, end)
      for (std::size_t i = begin; i < end; ++i)
        lines[i - begin] = trace_one(direct_eval, cfg, seeds[i], ds, r_end,
                                     r_escape, b_floor);
    }
    const double batch_integration = seconds(integration_start);
    integration += batch_integration;
    const auto conversion_start = Clock::now();
    struct Diagnostic { bool finite; };
    std::vector<Diagnostic> checks(lines.size());
    for (std::size_t j = 0; j < lines.size(); ++j) {
      bool finite = true;
      for (const auto &v : lines[j].vertices)
        finite = finite && std::isfinite(v.x) && std::isfinite(v.y) && std::isfinite(v.z);
      checks[j] = {finite};
    }
    conversion += seconds(conversion_start);
    const auto serialization_start = Clock::now();
    if (cfg.fieldline_write_output) write_lines(cfg.fieldline_output_file, lines, begin);
    for (std::size_t j = 0; j < lines.size(); ++j) {
      const auto &line = lines[j];
      if (diagnostics) {
        const auto &v0 = line.vertices.front(), &v1 = line.vertices.back();
        diagnostics << begin+j << ',' << line.status << ',' << line.backward << ','
                    << line.forward << ',' << line.vertices.size() << ',' << checks[j].finite
                    << ',' << v0.x << ',' << v0.y << ',' << v0.z
                    << ',' << v1.x << ',' << v1.y << ',' << v1.z << '\n';
      }
      if (!cfg.fieldline_representative_file.empty() && begin+j < 24)
        representative.push_back(line);
    }
    if (diagnostics) diagnostics.flush();
    if (!cfg.fieldline_representative_file.empty() && begin < 24)
      write_lines(cfg.fieldline_representative_file, representative);
    serialization += seconds(serialization_start);
    if (metrics) {
      metrics << "{\"type\":\"checkpoint\",\"seeds\":" << end
              << ",\"preparation\":" << preparation << ",\"seed_setup\":" << seed_setup
              << ",\"integration\":" << integration << ",\"conversion\":" << conversion
              << ",\"serialization\":" << serialization
              << ",\"omp_max_threads\":" << omp_get_max_threads()
              << ",\"batch_integration\":" << batch_integration << "}\n";
      metrics.flush();
    }
  }
}
