#pragma once
#include <Kokkos_Core.hpp>
#include <cmath>
#include <vector>

// ---------------------------------------------------------------------------
// Green's function kernel G(x', x) for the exterior spherical boundary
// integral, with the SOURCE ON THE UNIT SPHERE (|x'| = 1) and the target at an
// arbitrary radius r_t >= 1. Shared by the potential solve (potential_module)
// and the field-line tracer (fieldline_module).
//
// Expanding the exterior Neumann Green's function in Legendre polynomials,
//
//   G = sum_l (2l+1)/(l+1) * P_l(cos gamma) / r_t^(l+1)
//
// and splitting (2l+1)/(l+1) = 2 - 1/(l+1) gives the closed form
//
//   G = 2/R - ln(1 + R - r_t*cos gamma) + ln(r_t*(1 - cos gamma))
//
// with R = |x - x'| and gamma the angle between x and x'. The 2/R piece comes
// from the generating function sum_l P_l t^l = 1/sqrt(1-2ut+t^2) at t = 1/r_t;
// the logarithm from its integral over t. (The r_t inside the second logarithm
// used to be written r_s; the two coincide on the surface, which is why the
// surface-only solver was correct, but off-surface the r_s form is short by
// ln(r_t).)
//
// That two-logarithm form is NOT usable off the surface: at cos gamma = 1 --
// a target sitting directly above a source point, which happens for every
// target on every shell -- both logarithms diverge and their finite difference
// evaluates to inf - inf = NaN.
//
// Substituting s = 1 - cos gamma and rationalising removes the cancellation
// entirely. With R^2 = (r_t-1)^2 + 2*r_t*s,
//
//   1 + R - r_t*cos gamma = R - (r_t-1) + r_t*s = r_t*s * [2/(R+r_t-1) + 1]
//
// so the ratio inside the logarithm collapses to a form with no singular
// factors at all:
//
//   G = 2/R + ln( (R + r_t - 1) / (R + r_t + 1) )
//
// This is algebraically identical to the expression above (verified against a
// direct Legendre summation), is finite and well conditioned for every
// cos gamma including 1, and needs neither the dot product nor cos gamma. The
// only remaining singularity is the genuine one at R = 0, r_t = 1, i.e. a
// source coincident with a surface target. That term is never evaluated: see
// the singularity-subtraction note in potential_module.cpp, where it drops out
// exactly.
//
// The bodies here are pure arithmetic (no I/O, no exceptions, no std::
// containers) so they can be tagged KOKKOS_INLINE_FUNCTION as-is during the
// Kokkos port. The source-surface (PFSS) kernel is built on top of these as an
// additive correction -- see SourceSurface below.
// ---------------------------------------------------------------------------
KOKKOS_INLINE_FUNCTION
double green_function_precomp(double xs, double ys, double zs, double xt,
                              double yt, double zt, double rt) {
  const double R = Kokkos::sqrt((xs - xt) * (xs - xt) + (ys - yt) * (ys - yt) +
                                (zs - zt) * (zs - zt));
  return (2.0 / R) + Kokkos::log((R + rt - 1.0) / (R + rt + 1.0));
}

KOKKOS_INLINE_FUNCTION
double green_function(double xs, double ys, double zs, double xt, double yt,
                      double zt) {
  const double rt = Kokkos::sqrt(xt * xt + yt * yt + zt * zt);
  return green_function_precomp(xs, ys, zs, xt, yt, zt, rt);
}

// ---------------------------------------------------------------------------
// Gradient of G with respect to the TARGET point, for evaluating
// B = -grad(Psi) off the surface. Differentiating the rationalised form with
// d = x_t - x_s, grad_t R = d/R, grad_t r_t = x_t/r_t, and
// 1/(A-1) - 1/(A+1) = 2/(A^2-1) at A = R + r_t:
//
//   grad_t G = -(2/R^3) d + [ 2 / ((R + r_t)^2 - 1) ] * ( d/R + x_t/r_t )
//
// Like G itself this is well conditioned everywhere in r_t > 1: for a target
// directly above a source, (R+r_t)^2 - 1 ~ 2R + 2(r_t-1) > 0, so the log term
// contributes a benign ~1/R and the only strong singularity is the genuine
// -2d/R^3 at a coincident source.
//
// The zeroth moment of G, integral_{S^2} G dS = 4*pi/r_t, differentiates under
// the integral sign (valid for r_t > 1) to the exactly known vector moment
//
//   integral_{S^2} grad_t G(y, x_t) dS(y) = -(4*pi/r_t^3) x_t
//
// which plays the same role for the field-line tracer's near-surface
// singularity subtraction as the scalar moment does in potential_module.cpp.
// ---------------------------------------------------------------------------
KOKKOS_INLINE_FUNCTION
void green_function_gradient_precomp(double xs, double ys, double zs, double xt,
                                     double yt, double zt, double rt,
                                     double &gx, double &gy, double &gz) {
  const double dx = xt - xs;
  const double dy = yt - ys;
  const double dz = zt - zs;
  const double R = Kokkos::sqrt(dx * dx + dy * dy + dz * dz);

  const double A = R + rt;
  const double c_log = 2.0 / (A * A - 1.0);
  const double c_R = -2.0 / (R * R * R) + c_log / R;
  const double c_r = c_log / rt;

  gx = c_R * dx + c_r * xt;
  gy = c_R * dy + c_r * yt;
  gz = c_R * dz + c_r * zt;
}

KOKKOS_INLINE_FUNCTION
void green_function_gradient(double xs, double ys, double zs, double xt,
                             double yt, double zt, double &gx, double &gy,
                             double &gz) {
  const double rt = Kokkos::sqrt(xt * xt + yt * yt + zt * zt);
  green_function_gradient_precomp(xs, ys, zs, xt, yt, zt, rt, gx, gy, gz);
}

// ---------------------------------------------------------------------------
// Near-field band for singularity subtraction: r_t - 1 < h, with
// h = sqrt(4*pi/N) the mean surface point spacing. See the derivation and the
// measured crossover in potential_module.cpp -- farther out than h the
// subtraction HURTS, so the SCALAR potential solve restricts it to this band.
//
// This is scalar-only. The vector field (eval_B in field_eval.hpp) subtracts
// unconditionally: its exact moment is smooth at every radius, so the
// mechanism behind this crossover has no analogue there and subtraction never
// loses. Do not reuse this predicate for B -- doing so cost a 700x error jump
// across r = 1 + h. See field_eval.hpp for the measurements.
// ---------------------------------------------------------------------------
KOKKOS_INLINE_FUNCTION
bool use_subtraction(double rt, double h) { return (rt - 1.0) < h; }

// ---------------------------------------------------------------------------
// SOURCE-SURFACE (PFSS) KERNEL
// ---------------------------------------------------------------------------
// The kernels above solve the exterior Neumann problem with psi -> 0 at
// infinity. The PFSS model instead closes the domain at r = R_ss with
// B_theta = B_phi = 0, i.e. psi = 0 there and the field purely radial above.
//
// Writing psi = sum c_lm [r^l - R_ss^(2l+1) r^-(l+1)] Y_lm (which vanishes at
// R_ss by construction) and imposing B_r = -d(psi)/dr at r = 1 gives the
// harmonic multiplier
//
//   M_l(r) = [ R_ss^(2l+1)/r^(l+1) - r^l ] / [ l + (l+1) R_ss^(2l+1) ]
//
// so that psi = sum_lm B_r,lm M_l(r) Y_lm, and the kernel is
//
//   G_ss(r, u) = sum_l (2l+1) M_l(r) P_l(u),      u = cos(gamma)
//
// Sanity properties, all verified numerically: -M_l'(1) = 1 (the boundary
// condition is recovered), M_l(R_ss) = 0 (the tangential field vanishes on the
// source surface), and M_l -> 1/[(l+1) r^(l+1)] as R_ss -> infinity (the open
// kernel above).
//
// NO CLOSED FORM -- AND WHY THAT COSTS NOTHING HERE. R_ss^(2l+1) sits in the
// denominator, so the generating-function identity that collapsed the open
// kernel to 2/R + log(...) does not close. But the DIFFERENCE from the open
// multiplier does converge geometrically:
//
//   C_l(r) = M_l(r) - 1/[(l+1) r^(l+1)]
//          = -[ l + (l+1) r^(2l+1) ] / [ (l+1) r^(l+1) ( l + (l+1) R_ss^(2l+1) ) ]
//
//   G_ss(r, u) = G(r, u) + sum_{l=0}^{L} (2l+1) C_l(r) P_l(u)
//
// Successive terms fall by exactly r/R_ss^2, worst case 1/R_ss at r = R_ss, so
//
//   L(r) = ceil(39 / ln(R_ss^2 / r))
//
// reaches double precision (measured truncated tail <= 3.3e-17 relative). At
// the standard R_ss = 2.5 that is L = 22 on the surface and 43 at the top.
//
// This is a truncation of a SMOOTH, GEOMETRICALLY CONVERGENT REMAINDER at
// machine precision -- NOT a truncation of the boundary data, which is what
// limits spherical-harmonic PFSS codes. The full-resolution magnetogram still
// enters the quadrature untruncated; L controls only how many terms of an
// analytic correction are summed, and pushing it higher changes nothing beyond
// roundoff. The distinction matters and is worth stating plainly.
//
// TWO CONSEQUENCES THAT KEEP THE REST OF THE SOLVER UNCHANGED:
//
//  1. The correction series is analytic everywhere in 1 <= r <= R_ss (the
//     ratio is bounded by 1/R_ss < 1 even at u = 1). All singular behaviour
//     stays in the open kernel, so the near-band singularity subtraction and
//     its band predicate carry over verbatim.
//
//  2. Both exact moments survive. Only l = 0 contributes, and
//     M_0 = 1/r - 1/R_ss:
//
//       integral G_ss dS       = 4*pi (1/r_t - 1/R_ss)   <- replaces 4*pi/r_t
//       integral grad_t G_ss dS = -(4*pi/r_t^3) x_t      <- UNCHANGED
//
//     The vector moment is untouched because the -1/R_ss offset is constant in
//     r and differentiates away. So eval_B needs no change to its moment term.
//
// COST: O(L) extra flops per source-target pair. That is the real price of
// this design and it grows as R_ss -> 1. The correction is smooth in (r, u),
// so tabulate-and-interpolate is available if it ever matters; not done yet.
// ---------------------------------------------------------------------------

// Cap on the correction series length. L = ceil(39/ln(R_ss^2/r)) exceeds this
// only for R_ss < ~1.08, which is far below any physical source surface
// (typical values are 1.5 to 3.5). RadialGridModule rejects such a run rather
// than silently truncating.
constexpr int SS_MAX_L = 512;

KOKKOS_INLINE_FUNCTION
int ss_lmax(double rss, double r) {
  const double ratio = (rss * rss) / r;
  if (ratio <= 1.0)
    return SS_MAX_L; // not reachable for r <= rss < rss^2; defensive only
  const int l = static_cast<int>(Kokkos::ceil(39.0 / Kokkos::log(ratio)));
  return (l < 0) ? 0 : (l > SS_MAX_L ? SS_MAX_L : l);
}

// Per-radius coefficients of the correction series. Depends only on r, so it is
// built once per target (O(L)) and reused across the whole O(N) source loop.
//
// The textbook forms of C_l and C_l' both overflow: R_ss^(2l+1) exceeds
// double range by l ~ 350 at R_ss = 2.5, and r^(l-1) does the same. Dividing
// through by R_ss^(2l+1) and tracking
//
//   q = R_ss^-(2l+1),   a = q r^-(l+1),   b = q r^l
//
// by multiplicative recurrence keeps every quantity bounded (each ratio is
// < 1), gives
//
//   C_l  = -[ l a + (l+1) b ] / [ (l+1) ( l q + l + 1 ) ]
//   C_l' = -l ( b - a ) / [ r ( l q + l + 1 ) ]
//
// and underflows gracefully to zero past the truncation point. Verified
// against the textbook forms to 4e-15 relative.
struct SourceSurface {
  double rss = 0.0; // <= 0: open kernel, correction disabled
  int lmax = -1;
  double c[SS_MAX_L + 1];  // (2l+1) * C_l(r)
  double cp[SS_MAX_L + 1]; // (2l+1) * C_l'(r)

  KOKKOS_INLINE_FUNCTION
  bool active() const { return rss > 0.0 && lmax >= 0; }
};

KOKKOS_INLINE_FUNCTION
void ss_init(SourceSurface &ss, double rss, double r) {
  ss.rss = rss;
  if (rss <= 0.0) {
    ss.lmax = -1;
    return;
  }
  ss.lmax = ss_lmax(rss, r);

  double q = 1.0 / rss;       // R_ss^-(2l+1)
  double a = 1.0 / (r * rss); // q * r^-(l+1)
  double b = 1.0 / rss;       // q * r^l
  const double inv_rss2 = 1.0 / (rss * rss);

  for (int l = 0; l <= ss.lmax; ++l) {
    const double den = l * q + (l + 1);
    const double two_l_1 = 2 * l + 1;
    ss.c[l] = -two_l_1 * (l * a + (l + 1) * b) / ((l + 1) * den);
    ss.cp[l] = -two_l_1 * l * (b - a) / (r * den);
    q *= inv_rss2;
    a *= inv_rss2 / r;
    b *= r * inv_rss2;
  }
}

// Harmonic multiplier M_l(r) and its radial derivative, for the analytic
// ground-truth modules. psi = sum_lm B_r,lm M_l(r) Y_lm, so a single-harmonic
// reference solution is just its surface value times these:
//
//   psi    = (l+1) M_l(r) Y_l          B_r = -(l+1) M_l'(r) Y_l
//   B_tan  = (l+1) M_l(r)/r * (tangential derivative of Y_l)
//
// With rss <= 0 these reduce to the open-kernel forms 1/[(l+1) r^(l+1)] and
// -1/r^(l+2), i.e. the familiar psi = Y_l/r^(l+1). Written with q = R_ss^-(2l+1)
// factored out of numerator and denominator, as in ss_init.
KOKKOS_INLINE_FUNCTION
void ss_multiplier(int l, double r, double rss, double &M, double &dM) {
  if (rss <= 0.0) {
    M = 1.0 / ((l + 1) * Kokkos::pow(r, l + 1));
    dM = -Kokkos::pow(r, -(l + 2));
    return;
  }
  const double q = Kokkos::pow(rss, -(2 * l + 1));
  const double den = l * q + (l + 1);
  M = (Kokkos::pow(r, -(l + 1)) - q * Kokkos::pow(r, l)) / den;
  dM = -((l + 1) * Kokkos::pow(r, -(l + 2)) + l * q * Kokkos::pow(r, l - 1)) /
       den;
}

// Exact zeroth moment of the kernel, integral_{S^2} G dS. Used by the
// singularity subtraction in potential_module. Reduces to 4*pi/r_t when the
// source surface is disabled.
KOKKOS_INLINE_FUNCTION
double green_moment(double rt, double rss) {
  return (rss > 0.0) ? 4.0 * M_PI * (1.0 / rt - 1.0 / rss) : 4.0 * M_PI / rt;
}

// PFSS kernel with precomputed target radius rt and unit direction r_hat.
KOKKOS_INLINE_FUNCTION
double green_function_precomp(double xs, double ys, double zs, double xt,
                              double yt, double zt, double rt, double rhx,
                              double rhy, double rhz, const SourceSurface &ss) {
  const double g = green_function_precomp(xs, ys, zs, xt, yt, zt, rt);
  if (!ss.active())
    return g;

  double u = xs * rhx + ys * rhy + zs * rhz;
  u = (u > 1.0) ? 1.0 : ((u < -1.0) ? -1.0 : u);

  double p0 = 1.0, p1 = u;
  double sum = ss.c[0] * p0;
  if (ss.lmax >= 1)
    sum += ss.c[1] * p1;
  for (int l = 2; l <= ss.lmax; ++l) {
    const double p = ((2 * l - 1) * u * p1 - (l - 1) * p0) / l;
    sum += ss.c[l] * p;
    p0 = p1;
    p1 = p;
  }
  return g + sum;
}

KOKKOS_INLINE_FUNCTION
double green_function(double xs, double ys, double zs, double xt, double yt,
                      double zt, const SourceSurface &ss) {
  const double rt = Kokkos::sqrt(xt * xt + yt * yt + zt * zt);
  return green_function_precomp(xs, ys, zs, xt, yt, zt, rt, xt / rt, yt / rt,
                                zt / rt, ss);
}

// Target gradient of the PFSS kernel with precomputed rt and r_hat.
KOKKOS_INLINE_FUNCTION
void green_function_gradient_precomp(double xs, double ys, double zs, double xt,
                                     double yt, double zt, double rt,
                                     double rhx, double rhy, double rhz,
                                     const SourceSurface &ss, double &gx,
                                     double &gy, double &gz) {
  green_function_gradient_precomp(xs, ys, zs, xt, yt, zt, rt, gx, gy, gz);
  if (!ss.active())
    return;

  double u = xs * rhx + ys * rhy + zs * rhz;
  u = (u > 1.0) ? 1.0 : ((u < -1.0) ? -1.0 : u);

  double p0 = 1.0, p1 = u;   // P_{l-1}, P_l
  double d0 = 0.0, d1 = 1.0; // P'_{l-1}, P'_l

  double radial = ss.cp[0] * p0; // sum (2l+1) C_l' P_l
  double tangent = 0.0;          // sum (2l+1) C_l  P_l'
  if (ss.lmax >= 1) {
    radial += ss.cp[1] * p1;
    tangent += ss.c[1] * d1;
  }
  for (int l = 2; l <= ss.lmax; ++l) {
    const double p = ((2 * l - 1) * u * p1 - (l - 1) * p0) / l;
    const double d = ((2 * l - 1) * (p1 + u * d1) - (l - 1) * d0) / l;
    radial += ss.cp[l] * p;
    tangent += ss.c[l] * d;
    p0 = p1;
    p1 = p;
    d0 = d1;
    d1 = d;
  }

  const double t = tangent / rt;
  gx += radial * rhx + t * (xs - u * rhx);
  gy += radial * rhy + t * (ys - u * rhy);
  gz += radial * rhz + t * (zs - u * rhz);
}

KOKKOS_INLINE_FUNCTION
void green_function_gradient(double xs, double ys, double zs, double xt,
                             double yt, double zt, const SourceSurface &ss,
                             double &gx, double &gy, double &gz) {
  const double rt = Kokkos::sqrt(xt * xt + yt * yt + zt * zt);
  green_function_gradient_precomp(xs, ys, zs, xt, yt, zt, rt, xt / rt, yt / rt,
                                  zt / rt, ss, gx, gy, gz);
}

// ---------------------------------------------------------------------------
// Zero-array, on-the-fly PFSS recurrence overloads for GPU/scattered-radius
// callers (e.g. direct field-line tracing). Computes C_l(r) and C_l'(r) inside
// the Legendre l-loop using only scalar (q, a, b) recurrences — no stack array.
// ---------------------------------------------------------------------------
KOKKOS_INLINE_FUNCTION
double green_function_precomp(double xs, double ys, double zs, double xt,
                              double yt, double zt, double rt, double rhx,
                              double rhy, double rhz, double rss) {
  const double g = green_function_precomp(xs, ys, zs, xt, yt, zt, rt);
  if (rss <= 0.0)
    return g;

  const int lmax = ss_lmax(rss, rt);
  double u = xs * rhx + ys * rhy + zs * rhz;
  u = (u > 1.0) ? 1.0 : ((u < -1.0) ? -1.0 : u);

  double q = 1.0 / rss;
  double a = 1.0 / (rt * rss);
  double b = 1.0 / rss;
  const double inv_rss2 = 1.0 / (rss * rss);
  const double inv_rt = 1.0 / rt;

  double p0 = 1.0, p1 = u;
  double sum = 0.0;

  for (int l = 0; l <= lmax; ++l) {
    double p;
    if (l == 0) {
      p = p0;
    } else if (l == 1) {
      p = p1;
    } else {
      p = ((2 * l - 1) * u * p1 - (l - 1) * p0) / l;
      p0 = p1;
      p1 = p;
    }
    const double den = l * q + (l + 1);
    const double two_l_1 = 2 * l + 1;
    const double c_l = -two_l_1 * (l * a + (l + 1) * b) / ((l + 1) * den);
    sum += c_l * p;

    q *= inv_rss2;
    a *= inv_rss2 * inv_rt;
    b *= rt * inv_rss2;
  }
  return g + sum;
}

KOKKOS_INLINE_FUNCTION
void green_function_gradient_precomp(double xs, double ys, double zs, double xt,
                                     double yt, double zt, double rt,
                                     double rhx, double rhy, double rhz,
                                     double rss, double &gx, double &gy,
                                     double &gz) {
  green_function_gradient_precomp(xs, ys, zs, xt, yt, zt, rt, gx, gy, gz);
  if (rss <= 0.0)
    return;

  const int lmax = ss_lmax(rss, rt);
  double u = xs * rhx + ys * rhy + zs * rhz;
  u = (u > 1.0) ? 1.0 : ((u < -1.0) ? -1.0 : u);

  double q = 1.0 / rss;
  double a = 1.0 / (rt * rss);
  double b = 1.0 / rss;
  const double inv_rss2 = 1.0 / (rss * rss);
  const double inv_rt = 1.0 / rt;

  double p0 = 1.0, p1 = u;
  double d0 = 0.0, d1 = 1.0;
  double radial = 0.0;
  double tangent = 0.0;

  for (int l = 0; l <= lmax; ++l) {
    double p, d;
    if (l == 0) {
      p = p0;
      d = d0;
    } else if (l == 1) {
      p = p1;
      d = d1;
    } else {
      p = ((2 * l - 1) * u * p1 - (l - 1) * p0) / l;
      d = ((2 * l - 1) * (p1 + u * d1) - (l - 1) * d0) / l;
      p0 = p1;
      p1 = p;
      d0 = d1;
      d1 = d;
    }
    const double den = l * q + (l + 1);
    const double two_l_1 = 2 * l + 1;
    const double c_l = -two_l_1 * (l * a + (l + 1) * b) / ((l + 1) * den);
    const double cp_l = -two_l_1 * l * (b - a) * inv_rt / den;
    radial += cp_l * p;
    tangent += c_l * d;

    q *= inv_rss2;
    a *= inv_rss2 * inv_rt;
    b *= rt * inv_rss2;
  }

  const double t = tangent * inv_rt;
  gx += radial * rhx + t * (xs - u * rhx);
  gy += radial * rhy + t * (ys - u * rhy);
  gz += radial * rhz + t * (zs - u * rhz);
}

// ---------------------------------------------------------------------------
// Compact per-shell PFSS coefficient table in device memory for fixed-shell
// sweeps (PotentialModule, BFieldModule). Avoids stack-allocating SourceSurface
// (~8.2 KB) inside GPU kernels while keeping O(L) coefficient setup hoisted
// out of the O(N^2) source-target loops.
// ---------------------------------------------------------------------------
struct SourceSurfaceTable {
  double rss = 0.0;
  Kokkos::View<double **> c;  // (n_radial, max_l + 1)
  Kokkos::View<double **> cp; // (n_radial, max_l + 1)
  Kokkos::View<int *> lmax;   // (n_radial)

  KOKKOS_INLINE_FUNCTION
  bool active(int k) const { return rss > 0.0 && lmax(k) >= 0; }
};

inline SourceSurfaceTable
build_source_surface_table(const std::vector<double> &radii, double rss) {
  SourceSurfaceTable tbl;
  tbl.rss = rss;
  const int n_radial = static_cast<int>(radii.size());
  tbl.lmax = Kokkos::View<int *>("ss_lmax", n_radial);
  if (rss <= 0.0 || n_radial == 0) {
    Kokkos::deep_copy(tbl.lmax, -1);
    return tbl;
  }

  int max_l = 0;
  auto h_lmax = Kokkos::create_mirror_view(tbl.lmax);
  for (int k = 0; k < n_radial; ++k) {
    h_lmax(k) = ss_lmax(rss, radii[k]);
    if (h_lmax(k) > max_l)
      max_l = h_lmax(k);
  }
  Kokkos::deep_copy(tbl.lmax, h_lmax);

  tbl.c = Kokkos::View<double **>("ss_c", n_radial, max_l + 1);
  tbl.cp = Kokkos::View<double **>("ss_cp", n_radial, max_l + 1);
  auto h_c = Kokkos::create_mirror_view(tbl.c);
  auto h_cp = Kokkos::create_mirror_view(tbl.cp);

  for (int k = 0; k < n_radial; ++k) {
    const double r = radii[k];
    const int lm = h_lmax(k);
    double q = 1.0 / rss;
    double a = 1.0 / (r * rss);
    double b = 1.0 / rss;
    const double inv_rss2 = 1.0 / (rss * rss);
    for (int l = 0; l <= lm; ++l) {
      const double den = l * q + (l + 1);
      const double two_l_1 = 2 * l + 1;
      h_c(k, l) = -two_l_1 * (l * a + (l + 1) * b) / ((l + 1) * den);
      h_cp(k, l) = -two_l_1 * l * (b - a) / (r * den);
      q *= inv_rss2;
      a *= inv_rss2 / r;
      b *= r * inv_rss2;
    }
  }
  Kokkos::deep_copy(tbl.c, h_c);
  Kokkos::deep_copy(tbl.cp, h_cp);
  return tbl;
}

KOKKOS_INLINE_FUNCTION
double green_function_precomp(double xs, double ys, double zs, double xt,
                              double yt, double zt, double rt, double rhx,
                              double rhy, double rhz,
                              const SourceSurfaceTable &sst, int k) {
  const double g = green_function_precomp(xs, ys, zs, xt, yt, zt, rt);
  if (!sst.active(k))
    return g;

  const int lm = sst.lmax(k);
  double u = xs * rhx + ys * rhy + zs * rhz;
  u = (u > 1.0) ? 1.0 : ((u < -1.0) ? -1.0 : u);

  double p0 = 1.0, p1 = u;
  double sum = sst.c(k, 0) * p0;
  if (lm >= 1)
    sum += sst.c(k, 1) * p1;
  for (int l = 2; l <= lm; ++l) {
    const double p = ((2 * l - 1) * u * p1 - (l - 1) * p0) / l;
    sum += sst.c(k, l) * p;
    p0 = p1;
    p1 = p;
  }
  return g + sum;
}

KOKKOS_INLINE_FUNCTION
void green_function_gradient_precomp(double xs, double ys, double zs, double xt,
                                     double yt, double zt, double rt,
                                     double rhx, double rhy, double rhz,
                                     const SourceSurfaceTable &sst, int k,
                                     double &gx, double &gy, double &gz) {
  green_function_gradient_precomp(xs, ys, zs, xt, yt, zt, rt, gx, gy, gz);
  if (!sst.active(k))
    return;

  const int lm = sst.lmax(k);
  double u = xs * rhx + ys * rhy + zs * rhz;
  u = (u > 1.0) ? 1.0 : ((u < -1.0) ? -1.0 : u);

  double p0 = 1.0, p1 = u;
  double d0 = 0.0, d1 = 1.0;

  double radial = sst.cp(k, 0) * p0;
  double tangent = 0.0;
  if (lm >= 1) {
    radial += sst.cp(k, 1) * p1;
    tangent += sst.c(k, 1) * d1;
  }
  for (int l = 2; l <= lm; ++l) {
    const double p = ((2 * l - 1) * u * p1 - (l - 1) * p0) / l;
    const double d = ((2 * l - 1) * (p1 + u * d1) - (l - 1) * d0) / l;
    radial += sst.cp(k, l) * p;
    tangent += sst.c(k, l) * d;
    p0 = p1;
    p1 = p;
    d0 = d1;
    d1 = d;
  }

  const double t = tangent / rt;
  gx += radial * rhx + t * (xs - u * rhx);
  gy += radial * rhy + t * (ys - u * rhy);
  gz += radial * rhz + t * (zs - u * rhz);
}
