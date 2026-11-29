#pragma once
#include "device_state.hpp"
#include "greens.hpp"
#include "structs.hpp"
#include <Kokkos_Core.hpp>
#include <cmath>
#include <limits>

// ---------------------------------------------------------------------------
// Evaluate B = -grad(Psi) at an arbitrary target point directly from the
// boundary integral, by differentiating the kernel with respect to the target:
//
//   B(x_t) = -1/(4*pi) sum_j grad_r[j] grad_t G(x_j, x_t) areas[j]
//
// The only state needed is the surface sources (x, y, z, areas, grad_r) -- no
// scalar potential solve. Shared by the field-line tracer (fieldline_module,
// arbitrary trace points) and the b_field module (every target of the 3-D
// grid, including the r = 1 surface shell).
//
// SUBTRACTION IS UNCONDITIONAL HERE. The same locally-constant-density
// subtraction as the potential solve is applied at every radius -- not only in
// a near band -- anchored at the nearest source i* (argmin R, found inside the
// same O(N) loop) and using the exact vector moment
// integral grad_t G dS = -(4*pi/r_t^3) x_t from greens.hpp:
//
//   sum_{j != i*} (g_j - g_i*) gradG_j A_j  +  g_i* * moment
//
// Off the surface the j = i* term of the subtracted sum is identically zero.
// Rather than adding i* into the running sums and subtracting it back out at
// the end (which suffers catastrophic cancellation whenever the target is very
// close to a surface source, since |grad_t G_{i*}| ~ 2/(r-1)^2), the current
// nearest-source candidate is held back and flushed into the sums only if a
// strictly closer source is encountered later in the loop. That way the final
// i* term never enters the accumulators at all, with zero extra passes.
//
// ON THE SURFACE (r_t = 1). Three things make the same formula the correct
// exterior boundary value of B rather than a special case:
//
//  1. The target coincides with one source, where R = 0 and grad_t G is
//     infinite. That term is skipped (detected as R == 0, not by index, since
//     this routine takes bare coordinates) and is chosen as the anchor i* with
//     a zero accumulated contribution -- which is exactly right, because its
//     true value (g_i - g_i) * gradG = 0 was never added in the first place.
//
//  2. The moment -(4*pi/r_t^3) x_t evaluates to -4*pi x_t at r_t = 1. That is
//     the EXTERIOR LIMIT; the Cauchy principal value at r_t = 1 would be
//     -2*pi x_t, and the missing -2*pi is precisely the jump in d(Psi)/dr
//     across the surface. Using the exterior-limit value returns the exterior
//     boundary value of B -- the one satisfying B_r = grad_r -- with no
//     separate jump term.
//
//  3. Subtraction is MANDATORY here, not an optimisation. At the target the
//     leading singularity -2d/R^3 splits into a radial part (d . r_hat = R^2/2,
//     a benign 1/R) and a tangential part of size 2/R^2 -- a Cauchy kernel,
//     divergent under plain quadrature. The (g_j - g_i) factor is O(R) and
//     tames it to an integrable ~1/R. That the same subtraction turns out to
//     help at every radius (see below) is a strengthening of this argument,
//     not a separate one.
//
// Two consequences worth knowing when reading shell-0 output: the moment is
// purely radial, so tangentially
//
//   B_tan = -1/(4*pi) sum_{j != i} (g_j - g_i) (gradG_j)_tan A_j
//
// while radially
//
//   B_r = grad_r[i] - 1/(4*pi) sum_{j != i} (g_j - g_i) (gradG_j . r_hat) A_j
//
// i.e. the computed B_r reproduces the boundary condition up to a pure
// quadrature-error term. That makes shell 0 a free accuracy diagnostic with a
// known exact answer.
//
// The body is pure arithmetic (no I/O, no exceptions, no allocation) so it can
// be tagged KOKKOS_INLINE_FUNCTION as-is during the Kokkos port, like the
// kernels in greens.hpp.
// ---------------------------------------------------------------------------
// Device-safe core implementation parameterized by a gradient-evaluation
// functor so both the zero-array on-the-fly PFSS recurrence (scattered radii)
// and the per-shell SourceSurfaceTable (fixed-shell sweeps) share one body.
template <class SourcesView, class GradKernel>
KOKKOS_INLINE_FUNCTION void
eval_B_impl(const SourcesView &src, double xt, double yt, double zt,
            GradKernel &&grad_kernel, double &Bx, double &By, double &Bz) {
  const int N = src.n_surface;
  const double rt = Kokkos::sqrt(xt * xt + yt * yt + zt * zt);

  constexpr double surface_tol = 1e-6;
  if (rt < 1.0 - surface_tol) {
    Bx = By = Bz = 0.0;
    return;
  }

  constexpr bool subtract = true;

  const double inv_rt = 1.0 / rt;
  const double rhx = xt * inv_rt, rhy = yt * inv_rt, rhz = zt * inv_rt;

  double sx = 0, sy = 0, sz = 0; // sum_{j != i*} g_j gradG_j A_j
  double kx = 0, ky = 0, kz = 0; // sum_{j != i*} gradG_j A_j
  int istar = -1;
  bool has_star_term = false;
  double R2min = Kokkos::Experimental::infinity_v<double>;
  double ax_star = 0, ay_star = 0, az_star = 0; // held-back gradG_{i*} A_{i*}

  for (int j = 0; j < N; ++j) {
    const double xs = src.x(j);
    const double ys = src.y(j);
    const double zs = src.z(j);
    const double dx = xt - xs;
    const double dy = yt - ys;
    const double dz = zt - zs;
    const double R2 = dx * dx + dy * dy + dz * dz;

    if (R2 == 0.0) {
      if (has_star_term) {
        const double gp = src.grad_r(istar);
        sx += gp * ax_star;
        sy += gp * ay_star;
        sz += gp * az_star;
        kx += ax_star;
        ky += ay_star;
        kz += az_star;
      }
      R2min = 0.0;
      istar = j;
      has_star_term = false;
      continue;
    }

    double gx, gy, gz;
    grad_kernel(xs, ys, zs, xt, yt, zt, rt, rhx, rhy, rhz, gx, gy, gz);
    const double A = src.areas(j);
    const double ax = gx * A;
    const double ay = gy * A;
    const double az = gz * A;

    if (subtract && R2 < R2min) {
      if (has_star_term) {
        const double gp = src.grad_r(istar);
        sx += gp * ax_star;
        sy += gp * ay_star;
        sz += gp * az_star;
        kx += ax_star;
        ky += ay_star;
        kz += az_star;
      }
      R2min = R2;
      istar = j;
      ax_star = ax;
      ay_star = ay;
      az_star = az;
      has_star_term = true;
    } else {
      const double g = src.grad_r(j);
      sx += g * ax;
      sy += g * ay;
      sz += g * az;
      if (subtract) {
        kx += ax;
        ky += ay;
        kz += az;
      }
    }
  }

  if (subtract && istar >= 0) {
    const double g0 = src.grad_r(istar);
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

// Device-safe eval_B for scattered radii (zero-array on-the-fly PFSS
// recurrence).
template <class SourcesView>
KOKKOS_INLINE_FUNCTION void eval_B(const SourcesView &src, double rss,
                                   double xt, double yt, double zt, double &Bx,
                                   double &By, double &Bz) {
  eval_B_impl(
      src, xt, yt, zt,
      KOKKOS_LAMBDA(double xs, double ys, double zs, double tx, double ty,
                    double tz, double rt, double rhx, double rhy, double rhz,
                    double &gx, double &gy, double &gz) {
        green_function_gradient_precomp(xs, ys, zs, tx, ty, tz, rt, rhx, rhy,
                                        rhz, rss, gx, gy, gz);
      },
      Bx, By, Bz);
}

// Device-safe eval_B for fixed-shell sweeps using a precomputed
// SourceSurfaceTable.
template <class SourcesView>
KOKKOS_INLINE_FUNCTION void
eval_B(const SourcesView &src, const SourceSurfaceTable &sst, int k, double xt,
       double yt, double zt, double &Bx, double &By, double &Bz) {
  eval_B_impl(
      src, xt, yt, zt,
      KOKKOS_LAMBDA(double xs, double ys, double zs, double tx, double ty,
                    double tz, double rt, double rhx, double rhy, double rhz,
                    double &gx, double &gy, double &gz) {
        green_function_gradient_precomp(xs, ys, zs, tx, ty, tz, rt, rhx, rhy,
                                        rhz, sst, k, gx, gy, gz);
      },
      Bx, By, Bz);
}

// Thin host-side overload for existing unit tests and host callers.
inline void eval_B(const SimState &state, double rss, double xt, double yt,
                   double zt, double &Bx, double &By, double &Bz) {
  const auto src = make_host_sources_view(state);
  eval_B(src, rss, xt, yt, zt, Bx, By, Bz);
}

// ---------------------------------------------------------------------------
// Custom Kokkos reducer for parallel team reduction of eval_B over j = 0..N-1
// while preserving the held-back nearest-source (i*) cancellation guard.
// ---------------------------------------------------------------------------
struct EvalBAccum {
  double sx = 0.0, sy = 0.0, sz = 0.0;
  double kx = 0.0, ky = 0.0, kz = 0.0;
  double R2min = Kokkos::Experimental::infinity_v<double>;
  double ax_star = 0.0, ay_star = 0.0, az_star = 0.0;
  double g_star = 0.0;
  int istar = -1;
  int has_star_term = 0;
};

struct EvalBReducer {
  using reducer = EvalBReducer;
  using value_type = EvalBAccum;
  using result_view_type = Kokkos::View<value_type, Kokkos::HostSpace>;

private:
  value_type *value_;

public:
  KOKKOS_INLINE_FUNCTION
  explicit EvalBReducer(value_type &val) : value_(&val) {}

  KOKKOS_INLINE_FUNCTION
  void join(value_type &dst, const value_type &src) const {
    dst.sx += src.sx;
    dst.sy += src.sy;
    dst.sz += src.sz;
    dst.kx += src.kx;
    dst.ky += src.ky;
    dst.kz += src.kz;

    if (src.istar < 0)
      return;

    if (dst.istar < 0) {
      dst.R2min = src.R2min;
      dst.istar = src.istar;
      dst.has_star_term = src.has_star_term;
      dst.ax_star = src.ax_star;
      dst.ay_star = src.ay_star;
      dst.az_star = src.az_star;
      dst.g_star = src.g_star;
      return;
    }

    const bool src_closer =
        (src.R2min < dst.R2min) ||
        (src.R2min == dst.R2min && src.istar < dst.istar);
    if (src_closer) {
      if (dst.has_star_term) {
        dst.sx += dst.g_star * dst.ax_star;
        dst.sy += dst.g_star * dst.ay_star;
        dst.sz += dst.g_star * dst.az_star;
        dst.kx += dst.ax_star;
        dst.ky += dst.ay_star;
        dst.kz += dst.az_star;
      }
      dst.R2min = src.R2min;
      dst.istar = src.istar;
      dst.has_star_term = src.has_star_term;
      dst.ax_star = src.ax_star;
      dst.ay_star = src.ay_star;
      dst.az_star = src.az_star;
      dst.g_star = src.g_star;
    } else {
      if (src.has_star_term) {
        dst.sx += src.g_star * src.ax_star;
        dst.sy += src.g_star * src.ay_star;
        dst.sz += src.g_star * src.az_star;
        dst.kx += src.ax_star;
        dst.ky += src.ay_star;
        dst.kz += src.az_star;
      }
    }
  }

  KOKKOS_INLINE_FUNCTION
  void init(value_type &val) const {
    val.sx = val.sy = val.sz = 0.0;
    val.kx = val.ky = val.kz = 0.0;
    val.R2min = Kokkos::Experimental::infinity_v<double>;
    val.ax_star = val.ay_star = val.az_star = 0.0;
    val.g_star = 0.0;
    val.istar = -1;
    val.has_star_term = 0;
  }

  KOKKOS_INLINE_FUNCTION
  value_type &reference() const { return *value_; }

  KOKKOS_INLINE_FUNCTION
  result_view_type view() const { return result_view_type(value_); }
};
