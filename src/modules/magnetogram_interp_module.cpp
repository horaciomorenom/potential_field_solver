#include "modules/magnetogram_interp_module.hpp"
#include "fits_utils.hpp"
#include <Kokkos_Core.hpp>
#include <Kokkos_ScatterView.hpp>
#include "sphere_utils.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

// ---------------------------------------------------------------------------
// Bilinear interpolation in (phi, cos_theta) space.
//
// The source grid (CEA magnetogram) is uniform in these coordinates:
//   phi_j   = (j + 0.5) * dphi,   j = 0 .. Nphi-1
//   cos_th_i = -1 + (i + 0.5) * d_cos,  i = 0 .. Ntheta-1  (south-to-north)
//
// For a target point (x, y, z) we compute (phi, cos_theta), map to
// fractional source indices, and bilinearly interpolate the 4 neighbours.
// Wraps in phi (periodic); clamps in cos_theta.
// ---------------------------------------------------------------------------
static void interp_bilinear(const FitsImage &img, SimState &state) {
  const int Nphi = img.Nphi;
  const int Ntheta = img.Ntheta;
  const double dphi = 2.0 * M_PI / Nphi;
  const double d_cos = 2.0 / Ntheta;

  for (int p = 0; p < state.point_count; ++p) {
    // Target point spherical coordinates
    double phi = std::atan2(state.y[p], state.x[p]);
    if (phi < 0.0)
      phi += 2.0 * M_PI;
    const double cos_theta = state.z[p];
    // sin(lat) = cos(theta), CEA rows are uniform in sin(lat)
    const double sin_lat = cos_theta;

    // Fractional source indices (cell-centred)
    double fj = phi / dphi - 0.5;
    double fi = (sin_lat + 1.0) / d_cos - 0.5;

    // Clamp latitude index
    fi = std::max(0.0, std::min(fi, static_cast<double>(Ntheta - 1)));

    int i0 = static_cast<int>(std::floor(fi));
    int i1 = i0 + 1;
    double wi = fi - i0;

    // Clamp row indices
    i0 = std::max(0, std::min(i0, Ntheta - 1));
    i1 = std::max(0, std::min(i1, Ntheta - 1));

    // Wrap longitude index (periodic)
    int j0 = static_cast<int>(std::floor(fj));
    double wj = fj - j0;
    j0 = ((j0 % Nphi) + Nphi) % Nphi;
    int j1 = (j0 + 1) % Nphi;

    // Bilinear interpolation
    double v00 = img.pixels[i0 * Nphi + j0];
    double v01 = img.pixels[i0 * Nphi + j1];
    double v10 = img.pixels[i1 * Nphi + j0];
    double v11 = img.pixels[i1 * Nphi + j1];

    state.grad_r[p] = (1 - wi) * ((1 - wj) * v00 + wj * v01) +
                      wi * ((1 - wj) * v10 + wj * v11);
  }
}

// ---------------------------------------------------------------------------
// First-order conservative (area-weighted) remapping.
//
// Two paths share the same exact total signed flux invariant:
//   sum_k grad_r[k] * areas[k] == sum_{i,j} B_src[i,j] * A_src.
//
// 1. Separable lat-lon target grids (uniform, uniform_cos_theta,
//    gauss_legendre, magnetogram): exact 1-D overlap weights in phi (periodic)
//    and mu = cos(theta) partition [-1, 1] using normalized row weights (which
//    recover exact spherical cell boundaries on all three lat-lon rules). Runs
//    in O(N_src + N_tgt), eliminates zero-holes under refinement, and preserves
//    constant fields with zero cell-to-cell jitter.
//
// 2. General / icosahedral target grids: splits each source pixel into sub x sub
//    equal-area sub-cells when refining (so fine target cells are not left
//    empty) and assigns each sub-cell to its exact nearest target vertex via a
//    read-only 3-D KD-tree in parallel with OpenMP.
// ---------------------------------------------------------------------------
namespace {

struct OverlapTerm {
  int src;
  double width;
};

struct LatLonLayout {
  int ntheta = 0;
  int nphi = 0;
  double phi0 = 0.0;
  std::vector<double> row_areas; // per-cell area on each row (north-to-south)
};

// Detect whether `state` is a separable north-to-south lat-lon grid.
bool detect_latlon_layout(const SimState &state, LatLonLayout &out) {
  const int N = state.point_count;
  if (N < 2 || static_cast<int>(state.x.size()) < N ||
      static_cast<int>(state.y.size()) < N ||
      static_cast<int>(state.z.size()) < N ||
      static_cast<int>(state.areas.size()) < N)
    return false;

  // Count how many leading points share the first row's z coordinate.
  int nphi = 1;
  while (nphi < N && std::abs(state.z[nphi] - state.z[0]) <= 1e-12)
    ++nphi;
  if (nphi < 2 || (N % nphi) != 0)
    return false;

  const int ntheta = N / nphi;
  const double dphi = 2.0 * M_PI / nphi;

  // Infer starting longitude phi0 from the first non-polar row.
  double phi0 = 0.0;
  bool found_phi0 = false;
  for (int i = 0; i < ntheta; ++i) {
    const int base = i * nphi;
    const double rxy =
        std::sqrt(state.x[base] * state.x[base] + state.y[base] * state.y[base]);
    if (rxy > 1e-9) {
      phi0 = std::atan2(state.y[base], state.x[base]);
      if (phi0 < 0.0)
        phi0 += 2.0 * M_PI;
      found_phi0 = true;
      break;
    }
  }
  if (!found_phi0)
    return false;

  out.row_areas.resize(ntheta);
  double prev_z = 2.0;
  for (int i = 0; i < ntheta; ++i) {
    const int base = i * nphi;
    const double z_row = state.z[base];
    const double a_row = state.areas[base];
    if (z_row >= prev_z - 1e-13 || a_row <= 0.0)
      return false;
    prev_z = z_row;
    out.row_areas[i] = a_row;

    const double sin_t = std::sqrt(std::max(0.0, 1.0 - z_row * z_row));
    for (int j = 0; j < nphi; ++j) {
      const int idx = base + j;
      if (std::abs(state.z[idx] - z_row) > 1e-11)
        return false;
      if (std::abs(state.areas[idx] - a_row) > 1e-11 * a_row)
        return false;
      const double phi = phi0 + j * dphi;
      const double ex = sin_t * std::cos(phi);
      const double ey = sin_t * std::sin(phi);
      if (std::abs(state.x[idx] - ex) > 1e-10 ||
          std::abs(state.y[idx] - ey) > 1e-10)
        return false;
    }
  }

  out.ntheta = ntheta;
  out.nphi = nphi;
  out.phi0 = phi0;
  return true;
}

void interp_conservative_latlon(const FitsImage &img, const LatLonLayout &grid,
                                SimState &state) {
  const int nphi_s = img.Nphi;
  const int ntheta_s = img.Ntheta;
  const double dphi_s = 2.0 * M_PI / nphi_s;
  const double dmu_s = 2.0 / ntheta_s;

  const int nphi_t = grid.nphi;
  const int ntheta_t = grid.ntheta;
  const double dphi_t = 2.0 * M_PI / nphi_t;

  // Target mu = cos(theta) cell edges (north-to-south, from +1 down to -1).
  // Normalizing row_areas to sum to 2 recovers exact spherical cell edges for
  // uniform, uniform_cos_theta, gauss_legendre, and magnetogram grids alike.
  double total_row_area = 0.0;
  for (double a : grid.row_areas)
    total_row_area += a;
  std::vector<double> mu_edge(ntheta_t + 1, 1.0);
  for (int it = 0; it < ntheta_t; ++it)
    mu_edge[it + 1] = mu_edge[it] - 2.0 * (grid.row_areas[it] / total_row_area);
  mu_edge[ntheta_t] = -1.0;

  // 1-D periodic overlap weights in phi: target col jt <- source cols js.
  std::vector<std::vector<OverlapTerm>> phi_ov(nphi_t);
  for (int jt = 0; jt < nphi_t; ++jt) {
    const double a = grid.phi0 + (jt - 0.5) * dphi_t;
    const double b = grid.phi0 + (jt + 0.5) * dphi_t;
    for (int shift_i = -1; shift_i <= 1; ++shift_i) {
      const double shift = shift_i * 2.0 * M_PI;
      const int js_lo =
          std::max(0, static_cast<int>(std::floor((a - shift) / dphi_s)) - 1);
      const int js_hi = std::min(
          nphi_s, static_cast<int>(std::ceil((b - shift) / dphi_s)) + 1);
      for (int js = js_lo; js < js_hi; ++js) {
        const double s0 = js * dphi_s + shift;
        const double s1 = (js + 1) * dphi_s + shift;
        const double w = std::min(b, s1) - std::max(a, s0);
        if (w > 0.0)
          phi_ov[jt].push_back({js, w});
      }
    }
  }

  // 1-D overlap weights in mu = cos(theta): target row it <- source rows is
  // (FITS source rows run south-to-north: [-1 + is*dmu_s, -1 + (is+1)*dmu_s]).
  std::vector<std::vector<OverlapTerm>> mu_ov(ntheta_t);
  for (int it = 0; it < ntheta_t; ++it) {
    const double lo = mu_edge[it + 1];
    const double hi = mu_edge[it];
    const int is_lo =
        std::max(0, static_cast<int>(std::floor((lo + 1.0) / dmu_s)) - 1);
    const int is_hi = std::min(
        ntheta_s, static_cast<int>(std::ceil((hi + 1.0) / dmu_s)) + 1);
    for (int is = is_lo; is < is_hi; ++is) {
      const double s0 = -1.0 + is * dmu_s;
      const double s1 = -1.0 + (is + 1) * dmu_s;
      const double w = std::min(hi, s1) - std::max(lo, s0);
      if (w > 0.0)
        mu_ov[it].push_back({is, w});
    }
  }

  // Separable contraction: first along longitude (O(ntheta_s * (nphi_s+nphi_t))),
  // then along sin(lat) (O(nphi_t * (ntheta_s+ntheta_t))).
  std::vector<double> tmp(static_cast<std::size_t>(ntheta_s) * nphi_t, 0.0);
  Kokkos::parallel_for(
      "interp_conservative_latlon_phi",
      Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>(0, ntheta_s),
      [&](const int is) {
        const double *src_row =
            &img.pixels[static_cast<std::size_t>(is) * nphi_s];
        double *dst_row = &tmp[static_cast<std::size_t>(is) * nphi_t];
        for (int jt = 0; jt < nphi_t; ++jt) {
          double acc = 0.0;
          for (const OverlapTerm &t : phi_ov[jt])
            acc += src_row[t.src] * t.width;
          dst_row[jt] = acc;
        }
      });

  Kokkos::parallel_for(
      "interp_conservative_latlon_mu",
      Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>(0, ntheta_t),
      [&](const int it) {
        const int row_off = it * nphi_t;
        for (int jt = 0; jt < nphi_t; ++jt) {
          double flux = 0.0;
          for (const OverlapTerm &t : mu_ov[it])
            flux +=
                tmp[static_cast<std::size_t>(t.src) * nphi_t + jt] * t.width;
          const int idx = row_off + jt;
          state.grad_r[idx] =
              (state.areas[idx] > 0.0) ? flux / state.areas[idx] : 0.0;
        }
      });
}

// Minimal static 3-D KD-tree for exact nearest-vertex queries on the unit sphere
// (on the unit sphere, maximizing dot(s, t) is equivalent to minimizing |s - t|^2).
struct SphereKDTree {
  struct Node {
    double px, py, pz;
    int idx;
    int left = -1;
    int right = -1;
    int axis = 0;
  };
  std::vector<Node> nodes;

  void build(const SimState &state) {
    const int N = state.point_count;
    std::vector<int> order(N);
    std::iota(order.begin(), order.end(), 0);
    nodes.clear();
    nodes.reserve(N);
    build_rec(state, order, 0, N, 0);
  }

  int nearest(double qx, double qy, double qz) const {
    int best_idx = 0;
    double best_d2 = std::numeric_limits<double>::infinity();
    search_rec(0, qx, qy, qz, best_idx, best_d2);
    return best_idx;
  }

private:
  static double coord(const SimState &s, int idx, int axis) {
    return (axis == 0) ? s.x[idx] : ((axis == 1) ? s.y[idx] : s.z[idx]);
  }

  int build_rec(const SimState &state, std::vector<int> &order, int lo, int hi,
                int depth) {
    if (lo >= hi)
      return -1;
    const int axis = depth % 3;
    const int mid = lo + (hi - lo) / 2;
    std::nth_element(order.begin() + lo, order.begin() + mid,
                     order.begin() + hi, [&](int a, int b) {
                       return coord(state, a, axis) < coord(state, b, axis);
                     });
    const int v = order[mid];
    const int me = static_cast<int>(nodes.size());
    nodes.push_back({state.x[v], state.y[v], state.z[v], v, -1, -1, axis});
    const int left = build_rec(state, order, lo, mid, depth + 1);
    const int right = build_rec(state, order, mid + 1, hi, depth + 1);
    nodes[me].left = left;
    nodes[me].right = right;
    return me;
  }

  void search_rec(int u, double qx, double qy, double qz, int &best_idx,
                  double &best_d2) const {
    if (u < 0)
      return;
    const Node &n = nodes[u];
    const double dx = qx - n.px, dy = qy - n.py, dz = qz - n.pz;
    const double d2 = dx * dx + dy * dy + dz * dz;
    if (d2 < best_d2) {
      best_d2 = d2;
      best_idx = n.idx;
    }
    const double diff = (n.axis == 0) ? dx : ((n.axis == 1) ? dy : dz);
    const int near = (diff < 0.0) ? n.left : n.right;
    const int far = (diff < 0.0) ? n.right : n.left;
    search_rec(near, qx, qy, qz, best_idx, best_d2);
    if (diff * diff < best_d2)
      search_rec(far, qx, qy, qz, best_idx, best_d2);
  }
};

void interp_conservative_general(const FitsImage &img, SimState &state) {
  const int Nphi = img.Nphi;
  const int Ntheta = img.Ntheta;
  const int N = state.point_count;
  const double dphi = 2.0 * M_PI / Nphi;
  const double d_cos = 2.0 / Ntheta;

  // Target vertex spacing h_tgt ~ sqrt(4*pi/N). Split each source row into
  // uniform-in-theta sub-bands whose exact spherical weights (cos(th_a) -
  // cos(th_b)) telescope back to d_cos identically. Uniform angular spacing in
  // theta ensures polar target vertices are sampled even for coarse CEA maps
  // where the polar row spans a large colatitude arc, while staying 1x1 on
  // rows already finer than the target grid.
  const double h_tgt = std::sqrt(4.0 * M_PI / std::max(1, N));

  SphereKDTree tree;
  tree.build(state);

  Kokkos::View<double *, Kokkos::HostSpace> flux_view("interp_flux", N);
  auto scatter_flux = Kokkos::Experimental::create_scatter_view(flux_view);

  constexpr int kMaxSub = 64;
  Kokkos::parallel_for(
      "interp_conservative_general",
      Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>(0, Ntheta),
      [&](const int i) {
        auto access = scatter_flux.access();
        const double mu_lo = std::max(-1.0, -1.0 + i * d_cos);
        const double mu_hi = std::min(1.0, -1.0 + (i + 1) * d_cos);
        const double th_lo = std::acos(mu_hi); // smaller colatitude (north edge)
        const double th_hi = std::acos(mu_lo); // larger colatitude (south edge)
        const double dth = th_hi - th_lo;
        const int sub_th = std::min(
            kMaxSub,
            std::max(1, static_cast<int>(std::ceil(3.0 * dth / h_tgt))));
        const double step_th = dth / sub_th;

        for (int si = 0; si < sub_th; ++si) {
          const double ta = th_lo + si * step_th;
          const double tb =
              (si + 1 == sub_th) ? th_hi : th_lo + (si + 1) * step_th;
          const double ca = (si == 0) ? mu_hi : std::cos(ta);
          const double cb = (si + 1 == sub_th) ? mu_lo : std::cos(tb);
          const double dmu_sub = ca - cb;
          const double tmid = 0.5 * (ta + tb);
          const double cos_theta = std::cos(tmid);
          const double sin_theta = std::sin(tmid);

          const int sub_phi = std::min(
              kMaxSub,
              std::max(1, static_cast<int>(
                              std::ceil(3.0 * sin_theta * dphi / h_tgt))));
          const double sub_dphi = dphi / sub_phi;
          const double A_sub = dmu_sub * sub_dphi;

          for (int j = 0; j < Nphi; ++j) {
            const double val_flux =
                img.pixels[static_cast<std::size_t>(i) * Nphi + j] * A_sub;
            const double phi0 = j * dphi;
            for (int sj = 0; sj < sub_phi; ++sj) {
              const double phi_src = phi0 + (sj + 0.5) * sub_dphi;
              const double sx = sin_theta * std::cos(phi_src);
              const double sy = sin_theta * std::sin(phi_src);
              const double sz = cos_theta;
              const int nearest = tree.nearest(sx, sy, sz);
              access(nearest) += val_flux;
            }
          }
        }
      });

  Kokkos::Experimental::contribute(flux_view, scatter_flux);

  for (int k = 0; k < N; ++k) {
    state.grad_r[k] =
        (state.areas[k] > 0.0) ? flux_view(k) / state.areas[k] : 0.0;
  }
}

} // namespace

static void interp_conservative(const FitsImage &img, SimState &state) {
  LatLonLayout layout;
  if (detect_latlon_layout(state, layout)) {
    interp_conservative_latlon(img, layout, state);
  } else {
    interp_conservative_general(img, state);
  }
}

// ---------------------------------------------------------------------------
// Module entry point
// ---------------------------------------------------------------------------
void MagnetogramInterpModule::execute(const RunConfig &cfg, SimState &state) {
  if (cfg.magnetogram_file.empty())
    throw std::runtime_error(
        "MagnetogramInterpModule: magnetogram_file not set");
  if (state.point_count == 0)
    throw std::runtime_error("MagnetogramInterpModule: grid not initialised");

  auto img = read_fits_gz(cfg.magnetogram_file);
  state.grad_r.resize(static_cast<std::size_t>(state.point_count));

  const std::string &method = cfg.interp_method;
  if (method == "bilinear" || method.empty()) {
    interp_bilinear(img, state);
  } else if (method == "conservative") {
    interp_conservative(img, state);
  } else {
    throw std::runtime_error(
        "MagnetogramInterpModule: unknown interp_method: " + method);
  }

  if (cfg.remove_monopole) {
    const double mean = subtract_area_weighted_mean(state.grad_r, state.areas);
    std::cout << "removed net monopole (mean B_r = " << mean << ") ";
  }
}
