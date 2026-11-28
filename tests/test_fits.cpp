// ---------------------------------------------------------------------------
// fits_utils.cpp: gzipped FITS decoding (big-endian float/int, BSCALE/BZERO,
// non-finite pixels) plus the real CR2077 fixture.
// ---------------------------------------------------------------------------
#include "test_framework.hpp"
#include "test_helpers.hpp"
#include "fits_utils.hpp"

#include <cmath>
#include <limits>
#include <string>
#include <vector>

using namespace pfstest;

PFS_TEST(fits, float32_round_trip) {
  pfstest::TempDir tmp;
  pfstest::SyntheticFits s;
  s.bitpix = -32;
  s.naxis1 = 3;
  s.naxis2 = 2;
  s.values = {1.5, -2.25, 0.0, 3.75, 0.5, -4.0};
  const std::string path = tmp.path("f32.gz");
  pfstest::write_synthetic_fits(path, s);

  const FitsImage img = read_fits_gz(path);
  PFS_CHECK(img.Nphi == 3);
  PFS_CHECK(img.Ntheta == 2);
  PFS_REQUIRE(img.pixels.size() == 6);
  for (std::size_t i = 0; i < s.values.size(); ++i)
    PFS_CHECK_NEAR(img.pixels[i], s.values[i], 0.0);
}

PFS_TEST(fits, float64_round_trip) {
  pfstest::TempDir tmp;
  pfstest::SyntheticFits s;
  s.bitpix = -64;
  s.naxis1 = 2;
  s.naxis2 = 2;
  s.values = {1.0 / 3.0, -1e-12, 12345.6789, -0.0};
  const std::string path = tmp.path("f64.gz");
  pfstest::write_synthetic_fits(path, s);

  const FitsImage img = read_fits_gz(path);
  PFS_REQUIRE(img.pixels.size() == 4);
  PFS_CHECK_NEAR(img.pixels[0], 1.0 / 3.0, 0.0);
  PFS_CHECK_NEAR(img.pixels[2], 12345.6789, 0.0);
}

PFS_TEST(fits, int16_with_scale_and_zero) {
  pfstest::TempDir tmp;
  pfstest::SyntheticFits s;
  s.bitpix = 16;
  s.naxis1 = 4;
  s.naxis2 = 1;
  s.raw = {1, -2, 3, -4};
  s.bscale = 2.5;
  s.bzero = 10.0;
  const std::string path = tmp.path("i16.gz");
  pfstest::write_synthetic_fits(path, s);

  const FitsImage img = read_fits_gz(path);
  PFS_REQUIRE(img.pixels.size() == 4);
  PFS_CHECK_NEAR(img.pixels[0], 10.0 + 2.5 * 1, 1e-12);
  PFS_CHECK_NEAR(img.pixels[1], 10.0 + 2.5 * -2, 1e-12);
  PFS_CHECK_NEAR(img.pixels[2], 10.0 + 2.5 * 3, 1e-12);
  PFS_CHECK_NEAR(img.pixels[3], 10.0 + 2.5 * -4, 1e-12);
}

PFS_TEST(fits, int32_round_trip) {
  pfstest::TempDir tmp;
  pfstest::SyntheticFits s;
  s.bitpix = 32;
  s.naxis1 = 3;
  s.naxis2 = 1;
  s.raw = {-100000, 200000, 0};
  const std::string path = tmp.path("i32.gz");
  pfstest::write_synthetic_fits(path, s);

  const FitsImage img = read_fits_gz(path);
  PFS_REQUIRE(img.pixels.size() == 3);
  PFS_CHECK_NEAR(img.pixels[0], -100000.0, 0.0);
  PFS_CHECK_NEAR(img.pixels[1], 200000.0, 0.0);
  PFS_CHECK_NEAR(img.pixels[2], 0.0, 0.0);
}

PFS_TEST(fits, non_finite_pixels_become_zero) {
  pfstest::TempDir tmp;
  pfstest::SyntheticFits s;
  s.bitpix = -32;
  s.naxis1 = 3;
  s.naxis2 = 1;
  s.values = {1.0, std::numeric_limits<double>::quiet_NaN(),
              std::numeric_limits<double>::infinity()};
  const std::string path = tmp.path("nan.gz");
  pfstest::write_synthetic_fits(path, s);

  const FitsImage img = read_fits_gz(path);
  PFS_REQUIRE(img.pixels.size() == 3);
  PFS_CHECK_NEAR(img.pixels[0], 1.0, 0.0);
  PFS_CHECK_NEAR(img.pixels[1], 0.0, 0.0);
  PFS_CHECK_NEAR(img.pixels[2], 0.0, 0.0);
  for (double v : img.pixels)
    PFS_CHECK(std::isfinite(v));
}

PFS_TEST(fits, missing_end_throws) {
  pfstest::TempDir tmp;
  pfstest::SyntheticFits s;
  s.bitpix = -32;
  s.naxis1 = 2;
  s.naxis2 = 2;
  s.values = {1, 2, 3, 4};
  s.add_end = false;
  const std::string path = tmp.path("noend.gz");
  pfstest::write_synthetic_fits(path, s);
  PFS_CHECK_THROWS_MSG(read_fits_gz(path), "END keyword not found");
}

PFS_TEST(fits, truncated_data_throws) {
  pfstest::TempDir tmp;
  pfstest::SyntheticFits s;
  s.bitpix = -32;
  s.naxis1 = 2;
  s.naxis2 = 2;
  s.values = {1, 2, 3, 4};
  s.truncate_bytes = 4;
  const std::string path = tmp.path("short.gz");
  pfstest::write_synthetic_fits(path, s);
  PFS_CHECK_THROWS_MSG(read_fits_gz(path), "too short");
}

PFS_TEST(fits, unsupported_bitpix_throws) {
  pfstest::TempDir tmp;
  pfstest::SyntheticFits s;
  s.bitpix = 8;
  s.naxis1 = 2;
  s.naxis2 = 2;
  const std::string path = tmp.path("badbitpix.gz");
  pfstest::write_synthetic_fits(path, s);
  PFS_CHECK_THROWS_MSG(read_fits_gz(path), "unsupported BITPIX");
}

PFS_TEST(fits, missing_file_throws) {
  PFS_CHECK_THROWS_MSG(read_fits_gz("/nonexistent/nope.gz"), "cannot open");
}

PFS_TEST(fits, cr2077_fixture_dimensions) {
  const std::string path = source_path("initial_data/cr2077.gz").string();
  const FitsImage img = read_fits_gz(path);
  PFS_CHECK(img.Nphi == 360);
  PFS_CHECK(img.Ntheta == 180);
  PFS_REQUIRE(img.pixels.size() == 360u * 180u);
  for (double v : img.pixels)
    PFS_CHECK(std::isfinite(v));
}
