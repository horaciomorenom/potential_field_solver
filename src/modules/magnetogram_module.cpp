#include "modules/magnetogram_module.hpp"
#include "fits_utils.hpp"
#include "sphere_utils.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>

// ---------------------------------------------------------------------------
// MagnetogramModule: reads a gzipped FITS magnetogram and builds a
// uniform_cos_theta grid whose dimensions match the FITS image.
//
// The FITS data uses a Cylindrical Equal-Area (CEA) projection — uniform in
// sine-latitude — which maps directly to uniform_cos_theta (sin(lat) =
// cos(theta)), so no interpolation is needed: each pixel maps 1:1.
//
// Pixel centres are cell-centred in both directions (per CRPIX/CDELT in the
// FITS header): phi_j = (j+0.5)*dphi, sin(lat)_i = -1 + (i+0.5)*d_cos.
// The grid is built at exactly those centres.
// ---------------------------------------------------------------------------

void MagnetogramModule::execute(const RunConfig &cfg, SimState &state) {
  if (cfg.magnetogram_file.empty())
    throw std::runtime_error("MagnetogramModule: magnetogram_file not set");

  auto img = read_fits_gz(cfg.magnetogram_file);
  const int Nphi = img.Nphi;
  const int Ntheta = img.Ntheta;

  // Build uniform_cos_theta grid (same math as LatLonGridModule)
  const int N = Ntheta * Nphi;
  state.point_count = N;
  state.n_surface = N;
  state.x.resize(N);
  state.y.resize(N);
  state.z.resize(N);
  state.areas.resize(N);
  state.potential.assign(N, 0.0);
  state.grad_r.assign(N, 0.0);
  state.grad_phi.assign(N, 0.0);
  state.grad_theta.assign(N, 0.0);

  const double dphi = 2.0 * M_PI / Nphi;
  const double d_cos = 2.0 / Ntheta;
  const double area = d_cos * dphi;

  for (int i = 0; i < Ntheta; ++i) {
    const double cos_theta = 1.0 - (i + 0.5) * d_cos;
    const double sin_theta =
        std::sqrt(std::max(0.0, 1.0 - cos_theta * cos_theta));

    // FITS row index: south-to-north → reverse for north-to-south grid
    const int fits_row = Ntheta - 1 - i;

    for (int j = 0; j < Nphi; ++j) {
      const double phi = (j + 0.5) * dphi;
      const int idx = i * Nphi + j;

      state.x[idx] = sin_theta * std::cos(phi);
      state.y[idx] = sin_theta * std::sin(phi);
      state.z[idx] = cos_theta;
      state.areas[idx] = area;

      // Direct copy: FITS pixel → grad_r
      state.grad_r[idx] = img.pixels[fits_row * Nphi + j];
    }
  }

  if (cfg.remove_monopole) {
    const double mean = subtract_area_weighted_mean(state.grad_r, state.areas);
    std::cout << "removed net monopole (mean B_r = " << mean << ") ";
  }
}
