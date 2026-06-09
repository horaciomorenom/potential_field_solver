#include "fits_utils.hpp"
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <stdexcept>
#include <zlib.h>

// ---------------------------------------------------------------------------
// Internal helpers
// ---------------------------------------------------------------------------

static std::vector<char> decompress_gz(const std::string &path) {
  gzFile gz = gzopen(path.c_str(), "rb");
  if (!gz)
    throw std::runtime_error("fits_utils: cannot open " + path);

  std::vector<char> buf;
  char tmp[8192];
  int n;
  while ((n = gzread(gz, tmp, sizeof(tmp))) > 0)
    buf.insert(buf.end(), tmp, tmp + n);
  if (n < 0) {
    gzclose(gz);
    throw std::runtime_error("fits_utils: zlib read error on " + path);
  }
  gzclose(gz);
  return buf;
}

// Finds a header card by keyword and returns a pointer to its value (the
// text after '='), or nullptr. The scan is bounded by hdr_end so binary
// pixel data is never searched.
static const char *header_value(const std::vector<char> &data,
                                const char *keyword, size_t hdr_end) {
  const size_t key_len = std::strlen(keyword);
  const size_t limit = std::min(hdr_end, data.size());
  for (size_t off = 0; off + 80 <= limit; off += 80) {
    if (std::strncmp(&data[off], keyword, key_len) == 0 &&
        (data[off + key_len] == ' ' || data[off + key_len] == '=')) {
      const char *eq =
          static_cast<const char *>(std::memchr(&data[off], '=', 80));
      if (eq)
        return eq + 1;
    }
  }
  return nullptr;
}

static int header_int(const std::vector<char> &data, const char *keyword,
                      size_t hdr_end) {
  const char *v = header_value(data, keyword, hdr_end);
  return v ? std::atoi(v) : 0;
}

static double header_double(const std::vector<char> &data, const char *keyword,
                            size_t hdr_end, double fallback) {
  const char *v = header_value(data, keyword, hdr_end);
  return v ? std::atof(v) : fallback;
}

static size_t data_offset(const std::vector<char> &data) {
  for (size_t off = 0; off + 80 <= data.size(); off += 80) {
    if (std::strncmp(&data[off], "END", 3) == 0 &&
        (data[off + 3] == ' ' || off + 3 >= data.size())) {
      return ((off / 2880) + 1) * 2880;
    }
  }
  throw std::runtime_error("fits_utils: FITS END keyword not found");
}

static float decode_float_be(const char *p) {
  float val;
  std::memcpy(&val, p, 4);
#if __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
  auto *v = reinterpret_cast<unsigned char *>(&val);
  std::swap(v[0], v[3]);
  std::swap(v[1], v[2]);
#endif
  return val;
}

static double decode_double_be(const char *p) {
  double val;
  std::memcpy(&val, p, 8);
#if __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
  auto *v = reinterpret_cast<unsigned char *>(&val);
  std::swap(v[0], v[7]);
  std::swap(v[1], v[6]);
  std::swap(v[2], v[5]);
  std::swap(v[3], v[4]);
#endif
  return val;
}

static int16_t decode_int16_be(const char *p) {
  uint16_t raw =
      (static_cast<uint16_t>(static_cast<unsigned char>(p[0])) << 8) |
      static_cast<uint16_t>(static_cast<unsigned char>(p[1]));
  return static_cast<int16_t>(raw);
}

static int32_t decode_int32_be(const char *p) {
  uint32_t raw =
      (static_cast<uint32_t>(static_cast<unsigned char>(p[0])) << 24) |
      (static_cast<uint32_t>(static_cast<unsigned char>(p[1])) << 16) |
      (static_cast<uint32_t>(static_cast<unsigned char>(p[2])) << 8) |
      static_cast<uint32_t>(static_cast<unsigned char>(p[3]));
  return static_cast<int32_t>(raw);
}

// ---------------------------------------------------------------------------
// Public API
// ---------------------------------------------------------------------------

FitsImage read_fits_gz(const std::string &path) {
  auto data = decompress_gz(path);

  // Locate the end of the header first so keyword scans never touch the
  // binary pixel data.
  const size_t d_off = data_offset(data);

  FitsImage img;
  img.Nphi = header_int(data, "NAXIS1", d_off);
  img.Ntheta = header_int(data, "NAXIS2", d_off);
  if (img.Nphi <= 0 || img.Ntheta <= 0)
    throw std::runtime_error("fits_utils: invalid FITS dimensions");

  const int bitpix = header_int(data, "BITPIX", d_off);
  const int bpp = std::abs(bitpix) / 8;
  const size_t npix = static_cast<size_t>(img.Ntheta) * img.Nphi;

  // Physical value = BZERO + BSCALE * raw (FITS standard; mandatory for
  // integer BITPIX, identity for most float images).
  const double bscale = header_double(data, "BSCALE", d_off, 1.0);
  const double bzero = header_double(data, "BZERO", d_off, 0.0);

  if (data.size() < d_off + npix * bpp)
    throw std::runtime_error("fits_utils: FITS file too short");

  img.pixels.resize(npix);
  size_t n_bad = 0;
  for (size_t k = 0; k < npix; ++k) {
    const char *p = &data[d_off + k * bpp];
    double raw;
    if (bitpix == -32)
      raw = decode_float_be(p);
    else if (bitpix == -64)
      raw = decode_double_be(p);
    else if (bitpix == 16)
      raw = decode_int16_be(p);
    else if (bitpix == 32)
      raw = decode_int32_be(p);
    else
      throw std::runtime_error("fits_utils: unsupported BITPIX = " +
                               std::to_string(bitpix));
    double v = bzero + bscale * raw;
    // Missing data (NaN/Inf) would silently poison the O(N^2) potential
    // sum; replace with 0 and warn instead.
    if (!std::isfinite(v)) {
      v = 0.0;
      ++n_bad;
    }
    img.pixels[k] = v;
  }
  if (n_bad > 0)
    std::cerr << "fits_utils: warning: " << n_bad << " non-finite pixel(s) in "
              << path << " replaced with 0\n";
  return img;
}
