#pragma once
#include <cmath>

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
// Kokkos port. A source-surface (PFSS) kernel would be swapped in behind these
// same signatures.
// ---------------------------------------------------------------------------
inline double green_function(double xs, double ys, double zs, double xt,
                             double yt, double zt) {
  const double R = std::sqrt((xs - xt) * (xs - xt) + (ys - yt) * (ys - yt) +
                             (zs - zt) * (zs - zt));

  // Target radius; the source is on the unit sphere by construction.
  const double rt = std::sqrt(xt * xt + yt * yt + zt * zt);

  return (2 / R) + std::log((R + rt - 1) / (R + rt + 1));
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
inline void green_function_gradient(double xs, double ys, double zs, double xt,
                                    double yt, double zt, double &gx,
                                    double &gy, double &gz) {
  const double dx = xt - xs;
  const double dy = yt - ys;
  const double dz = zt - zs;
  const double R = std::sqrt(dx * dx + dy * dy + dz * dz);
  const double rt = std::sqrt(xt * xt + yt * yt + zt * zt);

  const double A = R + rt;
  const double c_log = 2.0 / (A * A - 1.0);
  const double c_R = -2.0 / (R * R * R) + c_log / R;
  const double c_r = c_log / rt;

  gx = c_R * dx + c_r * xt;
  gy = c_R * dy + c_r * yt;
  gz = c_R * dz + c_r * zt;
}

// ---------------------------------------------------------------------------
// Near-field band for singularity subtraction: r_t - 1 < h, with
// h = sqrt(4*pi/N) the mean surface point spacing. See the derivation and the
// measured crossover in potential_module.cpp -- farther out than h the
// subtraction HURTS, so both the potential solve and the field-line tracer
// restrict it to this band.
// ---------------------------------------------------------------------------
inline bool use_subtraction(double rt, double h) { return (rt - 1.0) < h; }
