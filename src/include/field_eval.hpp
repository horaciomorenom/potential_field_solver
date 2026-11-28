#pragma once
#include "greens.hpp"
#include "structs.hpp"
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
inline void eval_B(const SimState &state, double rss, double xt, double yt,
                   double zt, double &Bx, double &By, double &Bz) {
  const int N = state.n_surface;
  const double rt = std::sqrt(xt * xt + yt * yt + zt * zt);

  // The kernel is only valid outside the source surface. A point strictly
  // inside it (possible only with hand-tuned step/termination radii) returns
  // B = 0, which the tracer reports as a null termination instead of NaNs.
  //
  // The comparison needs a tolerance, not r_t < 1. A surface target's radius is
  // recomputed here from stored grid coordinates, which sit on the unit sphere
  // only to within their construction error -- a few ulp on the lat-lon grids
  // but ~1e-6 on the icosahedral one. An exact test silently zeroed a third of
  // shell 0 on lat-lon and nearly half of it on icosahedral.
  //
  // A point this marginally inside is harmless: the kernel's log term needs
  // R + r_t > 1, and the nearest OTHER source is a whole grid spacing away
  // (R ~ h >> 1e-6). The tracer is unaffected -- it terminates at r = 1 + 0.5h.
  constexpr double surface_tol = 1e-6;
  if (rt < 1.0 - surface_tol) {
    Bx = By = Bz = 0.0;
    return;
  }

  // Subtraction is applied at EVERY radius -- there is no near-field band here.
  //
  // The scalar solve restricts it to r_t - 1 < h because farther out the
  // constant-density sum is itself poorly resolved while the oscillatory B_r of
  // the plain sum lets aliasing cancel. That argument is specific to the scalar
  // kernel. For the vector kernel the exact moment is smooth and exact at every
  // radius, so the mechanism has no analogue and subtraction never loses.
  //
  // Measured (uniform, N = 12800, PFSS R_ss = 2.5, dipole; L2 of B_r against
  // the analytic field), subtracted vs plain:
  //
  //   (r-1)/h    1.2     1.6     6.0    16.0    32.0    47.9 (= R_ss)
  //   gain       700x    303x     37x     12x    7.8x    7.2x
  //
  // never worse anywhere, and O(h^2) at every radius. Restricting it to the
  // band also made B discontinuous across r = 1 + h -- a 700x jump in B_r,
  // growing like 1/h with resolution, sitting exactly where a pfsspy-matched
  // radial grid puts its first shell and where the tracer seeds by default.
  constexpr bool subtract = true;

  // PFSS correction coefficients, built once per call (O(L)) and reused across
  // the O(N) source loop. Inactive and free when rss <= 0. The tracer calls
  // this at scattered radii, so there is nothing to hoist any further.
  SourceSurface ss;
  ss_init(ss, rss, rt);

  const double inv_rt = 1.0 / rt;
  const double rhx = xt * inv_rt, rhy = yt * inv_rt, rhz = zt * inv_rt;

  double sx = 0, sy = 0, sz = 0; // sum_{j != i*} g_j gradG_j A_j
  double kx = 0, ky = 0, kz = 0; // sum_{j != i*} gradG_j A_j
  int istar = -1;
  bool has_star_term = false;
  double R2min = std::numeric_limits<double>::infinity();
  double ax_star = 0, ay_star = 0, az_star = 0; // held-back gradG_{i*} A_{i*}

  for (int j = 0; j < N; ++j) {
    const double dx = xt - state.x[j];
    const double dy = yt - state.y[j];
    const double dz = zt - state.z[j];
    const double R2 = dx * dx + dy * dy + dz * dz;

    // Coincident source (surface targets only): grad_t G is singular there and
    // the term's true subtracted value is zero. Flush any previously held-back
    // candidate, then anchor on j without evaluating grad_t G.
    if (R2 == 0.0) {
      if (has_star_term) {
        const double gp = state.grad_r[istar];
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
    green_function_gradient_precomp(state.x[j], state.y[j], state.z[j], xt, yt,
                                    zt, rt, rhx, rhy, rhz, ss, gx, gy, gz);
    const double A = state.areas[j];
    const double ax = gx * A;
    const double ay = gy * A;
    const double az = gz * A;

    if (subtract && R2 < R2min) {
      // Flush the previous nearest candidate now that j is closer; hold j back
      // so the final i* term never pollutes the running sums.
      if (has_star_term) {
        const double gp = state.grad_r[istar];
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
      const double g = state.grad_r[j];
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
    const double g0 = state.grad_r[istar];
    // i* was never added to sx/kx, so add only the locally constant density
    // evaluated with the exact moment. Unchanged by a source surface: the PFSS
    // multiplier only adds the constant -1/R_ss at l = 0, which differentiates
    // away. See greens.hpp.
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
