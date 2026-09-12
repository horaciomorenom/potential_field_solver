// ---------------------------------------------------------------------------
// greens.hpp: closed-form kernel, target gradient, exact moments and the PFSS
// correction series. These are the reference identities the whole solver rests
// on, so they get the tightest tolerances in the suite.
// ---------------------------------------------------------------------------
#include "test_framework.hpp"
#include "greens.hpp"

#include <cmath>
#include <vector>

namespace {

// Direct Legendre expansion of the open exterior Neumann kernel:
//   G = sum_l (2l+1)/(l+1) * P_l(cos gamma) / r_t^(l+1)
double legendre_kernel(double rt, double cg, int lmax) {
  double sum = 1.0 / rt; // l = 0: (1/1) * 1 / rt
  if (lmax >= 1)
    sum += 1.5 * cg / (rt * rt); // l = 1: (3/2) * P_1 / rt^2
  double p0 = 1.0, p1 = cg;
  for (int l = 2; l <= lmax; ++l) {
    const double p = ((2 * l - 1) * cg * p1 - (l - 1) * p0) / l;
    sum += (2.0 * l + 1.0) / (l + 1.0) * p / std::pow(rt, l + 1);
    p0 = p1;
    p1 = p;
  }
  return sum;
}

// Legendre polynomial P_l(u) by the three-term recurrence.
double legendre_p(int l, double u) {
  double p0 = 1.0, p1 = u;
  if (l == 0)
    return p0;
  for (int k = 2; k <= l; ++k) {
    const double p = ((2 * k - 1) * u * p1 - (k - 1) * p0) / k;
    p0 = p1;
    p1 = p;
  }
  return p1;
}

// Target on the +z source's meridian: source (0,0,1), target r*(sin,0,cos) so
// cos(gamma) = u exactly.
void target_for(double r, double u, double &xt, double &yt, double &zt) {
  const double st = std::sqrt(std::max(0.0, 1.0 - u * u));
  xt = r * st;
  yt = 0.0;
  zt = r * u;
}

} // namespace

PFS_TEST(greens, matches_legendre_expansion) {
  // r > 1 only: at r = 1 the Legendre series converges like sum P_l(u)/l and
  // 200 terms is not a usable reference (the closed form is still fine there,
  // which finite_directly_above_source and the gradient tests cover).
  const double rs[] = {1.5, 2.0, 2.5};
  const double cgs[] = {-1.0, -0.5, 0.0, 0.5, 0.9};
  for (double r : rs) {
    for (double cg : cgs) {
      double xt, yt, zt;
      target_for(r, cg, xt, yt, zt);
      const double got = green_function(0.0, 0.0, 1.0, xt, yt, zt);
      const double ref = legendre_kernel(r, cg, 200);
      PFS_CHECK_CLOSE(got, ref, 1e-12);
    }
  }
  // cos(gamma) = 1 is only singular at r = 1; at r > 1 the closed form must be
  // finite and still match the series.
  const double r = 1.5, cg = 1.0;
  double xt, yt, zt;
  target_for(r, cg, xt, yt, zt);
  const double got = green_function(0.0, 0.0, 1.0, xt, yt, zt);
  const double ref = legendre_kernel(r, cg, 200);
  PFS_CHECK_CLOSE(got, ref, 1e-12);
}

PFS_TEST(greens, finite_directly_above_source) {
  // Regression: the naive 2/R + log(...) - log(...) form evaluated to
  // inf - inf = NaN when a target sat directly above a source.
  const double rs[] = {1.0 + 1e-9, 1.5, 2.5};
  for (double r : rs) {
    const double g = green_function(0.0, 0.0, 1.0, 0.0, 0.0, r);
    PFS_CHECK_MSG(std::isfinite(g), "G is not finite at cos(gamma)=1, r=" << r);
  }
}

PFS_TEST(greens, gradient_matches_finite_difference) {
  const double xs = 0.267261241912424, ys = 0.534522483824849,
               zs = 0.801783725737273; // unit(1,2,3)
  const double r = 1.7;
  const double xt = 0.5 * r, yt = -0.2 * r, zt = 0.8 * r;
  const double h = 1e-6;

  double gx, gy, gz;
  green_function_gradient(xs, ys, zs, xt, yt, zt, gx, gy, gz);

  const double fd_x = (green_function(xs, ys, zs, xt + h, yt, zt) -
                       green_function(xs, ys, zs, xt - h, yt, zt)) /
                      (2 * h);
  const double fd_y = (green_function(xs, ys, zs, xt, yt + h, zt) -
                       green_function(xs, ys, zs, xt, yt - h, zt)) /
                      (2 * h);
  const double fd_z = (green_function(xs, ys, zs, xt, yt, zt + h) -
                       green_function(xs, ys, zs, xt, yt, zt - h)) /
                      (2 * h);

  PFS_CHECK_CLOSE(gx, fd_x, 1e-6);
  PFS_CHECK_CLOSE(gy, fd_y, 1e-6);
  PFS_CHECK_CLOSE(gz, fd_z, 1e-6);
}

PFS_TEST(greens, gradient_matches_finite_difference_pfss) {
  const double rss = 2.5;
  const double xs = 0.267261241912424, ys = 0.534522483824849,
               zs = 0.801783725737273;
  const double r = 1.7;
  const double xt = 0.5 * r, yt = -0.2 * r, zt = 0.8 * r;
  const double h = 1e-6;

  // (0.5, -0.2, 0.8) is not a unit direction, so the target radius is not r:
  // build the coefficients at the actual radius.
  const double rt = std::sqrt(xt * xt + yt * yt + zt * zt);

  // The correction coefficients depend on the target radius, which changes
  // under every perturbation, so rebuild them at each displaced point.
  auto g = [&](double px, double py, double pz) {
    const double pr = std::sqrt(px * px + py * py + pz * pz);
    SourceSurface ss;
    ss_init(ss, rss, pr);
    return green_function(xs, ys, zs, px, py, pz, ss);
  };

  SourceSurface ss;
  ss_init(ss, rss, rt);
  double gx, gy, gz;
  green_function_gradient(xs, ys, zs, xt, yt, zt, ss, gx, gy, gz);

  const double fd_x = (g(xt + h, yt, zt) - g(xt - h, yt, zt)) / (2 * h);
  const double fd_y = (g(xt, yt + h, zt) - g(xt, yt - h, zt)) / (2 * h);
  const double fd_z = (g(xt, yt, zt + h) - g(xt, yt, zt - h)) / (2 * h);

  PFS_CHECK_CLOSE(gx, fd_x, 1e-6);
  PFS_CHECK_CLOSE(gy, fd_y, 1e-6);
  PFS_CHECK_CLOSE(gz, fd_z, 1e-6);
}

PFS_TEST(greens, moments_are_exact) {
  for (double rt : {1.0, 1.3, 2.5}) {
    PFS_CHECK_CLOSE(green_moment(rt, 0.0), 4.0 * M_PI / rt, 1e-14);
    PFS_CHECK_CLOSE(green_moment(rt, 2.5),
                    4.0 * M_PI * (1.0 / rt - 1.0 / 2.5), 1e-14);
  }
}

PFS_TEST(greens, vector_moment_identity) {
  // integral_{S^2} grad_t G dS = -(4*pi/r_t^3) x_t, verified with a dense
  // Gauss-Legendre sphere. Unchanged by the source surface (documented).
  const double rss_values[] = {0.0, 2.5};
  for (double rss : rss_values) {
    const int ntheta = 40, nphi = 80;
    std::vector<double> mu, w;
    {
      // Reuse the grid module's node generator indirectly by asking for many
      // points is overkill; build nodes here with a simple Newton iteration.
      mu.assign(ntheta, 0.0);
      w.assign(ntheta, 0.0);
      for (int i = 0; i < ntheta; ++i) {
        double x = std::cos(M_PI * (i + 0.75) / (ntheta + 0.5));
        for (int it = 0; it < 100; ++it) {
          double p1 = 1.0, p2 = 0.0;
          for (int k = 0; k < ntheta; ++k) {
            const double p3 = p2;
            p2 = p1;
            p1 = ((2.0 * k + 1.0) * x * p2 - k * p3) / (k + 1.0);
          }
          const double dp = ntheta * (x * p1 - p2) / (x * x - 1.0);
          const double dx = -p1 / dp;
          x += dx;
          if (std::fabs(dx) < 1e-15)
            break;
        }
        double p1 = 1.0, p2 = 0.0;
        for (int k = 0; k < ntheta; ++k) {
          const double p3 = p2;
          p2 = p1;
          p1 = ((2.0 * k + 1.0) * x * p2 - k * p3) / (k + 1.0);
        }
        const double dp = ntheta * (x * p1 - p2) / (x * x - 1.0);
        mu[i] = x;
        w[i] = 2.0 / ((1.0 - x * x) * dp * dp);
      }
    }

    const double r = 1.5;
    const double xt = 0.3 * r, yt = -0.4 * r, zt = 0.866025403784439 * r;

    SourceSurface ss;
    ss_init(ss, rss, r);

    double sx = 0, sy = 0, sz = 0;
    const double dphi = 2.0 * M_PI / nphi;
    for (int i = 0; i < ntheta; ++i) {
      const double st = std::sqrt(std::max(0.0, 1.0 - mu[i] * mu[i]));
      for (int j = 0; j < nphi; ++j) {
        const double phi = j * dphi;
        const double xs = st * std::cos(phi);
        const double ys = st * std::sin(phi);
        const double zs = mu[i];
        double gx, gy, gz;
        if (rss > 0.0)
          green_function_gradient(xs, ys, zs, xt, yt, zt, ss, gx, gy, gz);
        else
          green_function_gradient(xs, ys, zs, xt, yt, zt, gx, gy, gz);
        const double A = w[i] * dphi;
        sx += gx * A;
        sy += gy * A;
        sz += gz * A;
      }
    }

    const double m = -4.0 * M_PI / (r * r * r);
    PFS_CHECK_CLOSE(sx, m * xt, 1e-6);
    PFS_CHECK_CLOSE(sy, m * yt, 1e-6);
    PFS_CHECK_CLOSE(sz, m * zt, 1e-6);
  }
}

PFS_TEST(greens, source_surface_multiplier_properties) {
  const double rss = 2.5;
  for (int l : {0, 1, 4, 10}) {
    double M, dM;
    ss_multiplier(l, 1.0, rss, M, dM);
    PFS_CHECK_CLOSE(-dM, 1.0, 1e-13); // boundary condition recovered
    double Mr, dMr;
    ss_multiplier(l, rss, rss, Mr, dMr);
    PFS_CHECK_NEAR(Mr, 0.0, 1e-14); // source surface: psi = 0

    // Large-R_ss limit recovers the open multiplier. The residual is O(1/R_ss)
    // (the l = 0 correction is -1/R_ss), so use a very large R_ss.
    double Mo, dMo;
    ss_multiplier(l, 1.7, 1e9, Mo, dMo);
    PFS_CHECK_CLOSE(Mo, 1.0 / ((l + 1) * std::pow(1.7, l + 1)), 1e-8);
  }
}

PFS_TEST(greens, pfss_kernel_matches_direct_series) {
  // The truncated correction has no closed form, so compare against a direct
  // sum of (2l+1) M_l(r) P_l(u) taken far past the truncation point. At r = 1
  // the open kernel's Legendre series does not decay, so 200 terms is not a
  // usable reference there; r > 1 converges geometrically and is exact to
  // machine precision well before l = 200.
  const double rss = 2.5;
  const double us[] = {-1.0, -0.3, 0.0, 0.5};
  for (double r : {1.5, 2.0, 2.5}) {
    for (double u : us) {
      double xt, yt, zt;
      target_for(r, u, xt, yt, zt);

      SourceSurface ss;
      ss_init(ss, rss, r);
      PFS_CHECK_GE(ss.lmax, 0);
      PFS_CHECK_LE(ss.lmax, SS_MAX_L);
      PFS_CHECK(ss.active());

      const double got = green_function(0.0, 0.0, 1.0, xt, yt, zt, ss);

      double ref = 0.0;
      for (int l = 0; l <= 200; ++l) {
        double M, dM;
        ss_multiplier(l, r, rss, M, dM);
        ref += (2.0 * l + 1.0) * M * legendre_p(l, u);
      }
      PFS_CHECK_CLOSE(got, ref, 1e-12);
    }
  }

  // Inactive source surface falls back to the open kernel bit-for-bit.
  SourceSurface off;
  ss_init(off, 0.0, 1.5);
  PFS_CHECK(!off.active());
  PFS_CHECK(green_function(0.0, 0.0, 1.0, 0.3, 0.0, 1.5, off) ==
            green_function(0.0, 0.0, 1.0, 0.3, 0.0, 1.5));
}

PFS_TEST(greens, ss_lmax_is_bounded) {
  for (double rss : {1.5, 2.0, 2.5, 3.5}) {
    for (double r : {1.0, 1.5, 2.0}) {
      if (r > rss)
        continue;
      const int l = ss_lmax(rss, r);
      PFS_CHECK_GE(l, 0);
      PFS_CHECK_LE(l, SS_MAX_L);
    }
  }
}

PFS_TEST(greens, use_subtraction_band) {
  const int N = 642;
  const double h = std::sqrt(4.0 * M_PI / N);
  PFS_CHECK(use_subtraction(1.0 + 0.5 * h, h));
  PFS_CHECK(!use_subtraction(1.0 + 1.5 * h, h));
}
