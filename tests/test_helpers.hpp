#pragma once
// ---------------------------------------------------------------------------
// Shared test utilities: module runners, numeric metrics, CSV reading, temp
// directories and a synthetic gzipped-FITS writer.
//
// PFS_SOURCE_DIR is injected by CMake so tests can reach initial_data/ and
// namelists/ regardless of the process working directory.
// ---------------------------------------------------------------------------
#include "structs.hpp"

#include "modules/b_field_module.hpp"
#include "modules/boundary_conds_module.hpp"
#include "modules/exact_potential_module.hpp"
#include "modules/exact_tangential_field_module.hpp"
#include "modules/fieldline_module.hpp"
#include "modules/icos_grid_module.hpp"
#include "modules/latlon_grid_module.hpp"
#include "modules/magnetogram_interp_module.hpp"
#include "modules/magnetogram_module.hpp"
#include "modules/output_module.hpp"
#include "modules/potential_module.hpp"
#include "modules/radial_grid_module.hpp"

#include <zlib.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#ifndef PFS_SOURCE_DIR
#define PFS_SOURCE_DIR "."
#endif

namespace pfstest {

// ---------------------------------------------------------------------------
// Paths and temporary directories
// ---------------------------------------------------------------------------

inline std::filesystem::path source_path(const std::string &rel) {
  return std::filesystem::path(PFS_SOURCE_DIR) / rel;
}

struct TempDir {
  std::filesystem::path dir;

  TempDir() {
    static int counter = 0;
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    dir = std::filesystem::temp_directory_path() /
          ("pfs_test_" + std::to_string(stamp) + "_" +
           std::to_string(counter++));
    std::filesystem::remove_all(dir);
    std::filesystem::create_directories(dir);
  }
  ~TempDir() {
    std::error_code ec;
    std::filesystem::remove_all(dir, ec);
  }
  TempDir(const TempDir &) = delete;
  TempDir &operator=(const TempDir &) = delete;

  std::string path(const std::string &name) const {
    return (dir / name).string();
  }
};

// ---------------------------------------------------------------------------
// Module runners
// ---------------------------------------------------------------------------

inline void run_latlon(const RunConfig &cfg, SimState &st) {
  LatLonGridModule().execute(cfg, st);
}
inline void run_icos(const RunConfig &cfg, SimState &st) {
  IcosGridModule().execute(cfg, st);
}
inline void run_radial(const RunConfig &cfg, SimState &st) {
  RadialGridModule().execute(cfg, st);
}
inline void run_bcs(const RunConfig &cfg, SimState &st) {
  BoundaryCondsModule().execute(cfg, st);
}
inline void run_potential(const RunConfig &cfg, SimState &st) {
  PotentialModule().execute(cfg, st);
}
inline void run_bfield(const RunConfig &cfg, SimState &st) {
  BFieldModule().execute(cfg, st);
}
inline void run_exact_potential(const RunConfig &cfg, SimState &st) {
  ExactPotentialModule().execute(cfg, st);
}
inline void run_exact_b(const RunConfig &cfg, SimState &st) {
  ExactTangentialFieldModule().execute(cfg, st);
}
inline void run_output(const RunConfig &cfg, SimState &st) {
  OutputModule().execute(cfg, st);
}

// ---------------------------------------------------------------------------
// Numeric metrics
// ---------------------------------------------------------------------------

inline double rel_l2(const std::vector<double> &a,
                     const std::vector<double> &b) {
  double num = 0.0, den = 0.0;
  const std::size_t n = std::min(a.size(), b.size());
  for (std::size_t i = 0; i < n; ++i) {
    const double d = a[i] - b[i];
    num += d * d;
    den += b[i] * b[i];
  }
  const double root = std::sqrt(num);
  return den > 0.0 ? root / std::sqrt(den) : root;
}

inline double area_rel_l2(const std::vector<double> &a,
                          const std::vector<double> &b,
                          const std::vector<double> &areas) {
  double num = 0.0, den = 0.0;
  const std::size_t n = std::min(std::min(a.size(), b.size()), areas.size());
  for (std::size_t i = 0; i < n; ++i) {
    const double d = a[i] - b[i];
    num += areas[i] * d * d;
    den += areas[i] * b[i] * b[i];
  }
  const double root = std::sqrt(num);
  return den > 0.0 ? root / std::sqrt(den) : root;
}

inline double max_abs_diff(const std::vector<double> &a,
                           const std::vector<double> &b) {
  double m = 0.0;
  const std::size_t n = std::min(a.size(), b.size());
  for (std::size_t i = 0; i < n; ++i)
    m = std::max(m, std::fabs(a[i] - b[i]));
  return m;
}

inline double sum(const std::vector<double> &v) {
  double s = 0.0;
  for (double x : v)
    s += x;
  return s;
}

inline double weighted_mean(const std::vector<double> &values,
                            const std::vector<double> &areas) {
  double s = 0.0, a = 0.0;
  const std::size_t n = std::min(values.size(), areas.size());
  for (std::size_t i = 0; i < n; ++i) {
    s += values[i] * areas[i];
    a += areas[i];
  }
  return a > 0.0 ? s / a : 0.0;
}

// ---------------------------------------------------------------------------
// CSV reading
// ---------------------------------------------------------------------------

struct CsvTable {
  std::vector<std::string> header;
  std::vector<std::vector<double>> rows;
};

inline std::vector<std::string> split_commas(const std::string &line) {
  std::vector<std::string> out;
  std::stringstream ss(line);
  std::string tok;
  while (std::getline(ss, tok, ','))
    out.push_back(tok);
  return out;
}

inline CsvTable read_csv(const std::string &path) {
  std::ifstream f(path);
  if (!f.is_open())
    throw std::runtime_error("read_csv: cannot open " + path);
  CsvTable t;
  std::string line;
  if (!std::getline(f, line))
    throw std::runtime_error("read_csv: empty file " + path);
  t.header = split_commas(line);
  while (std::getline(f, line)) {
    if (line.empty())
      continue;
    std::vector<double> row;
    for (const std::string &tok : split_commas(line))
      row.push_back(std::stod(tok));
    t.rows.push_back(std::move(row));
  }
  return t;
}

inline std::string read_text(const std::string &path) {
  std::ifstream f(path, std::ios::binary);
  if (!f.is_open())
    throw std::runtime_error("read_text: cannot open " + path);
  std::ostringstream ss;
  ss << f.rdbuf();
  return ss.str();
}

// ---------------------------------------------------------------------------
// Synthetic FITS writer (for fits_utils tests)
// ---------------------------------------------------------------------------

inline std::string fits_card(const std::string &key, const std::string &value) {
  std::string c = key;
  c.resize(8, ' ');
  c += "= ";
  c += value;
  c.resize(80, ' ');
  return c;
}

inline void append_be16(std::vector<char> &out, std::int16_t v) {
  const std::uint16_t u = static_cast<std::uint16_t>(v);
  out.push_back(static_cast<char>((u >> 8) & 0xff));
  out.push_back(static_cast<char>(u & 0xff));
}

inline void append_be32(std::vector<char> &out, std::int32_t v) {
  const std::uint32_t u = static_cast<std::uint32_t>(v);
  out.push_back(static_cast<char>((u >> 24) & 0xff));
  out.push_back(static_cast<char>((u >> 16) & 0xff));
  out.push_back(static_cast<char>((u >> 8) & 0xff));
  out.push_back(static_cast<char>(u & 0xff));
}

inline void append_be_float(std::vector<char> &out, float v) {
  std::uint32_t u;
  std::memcpy(&u, &v, 4);
  out.push_back(static_cast<char>((u >> 24) & 0xff));
  out.push_back(static_cast<char>((u >> 16) & 0xff));
  out.push_back(static_cast<char>((u >> 8) & 0xff));
  out.push_back(static_cast<char>(u & 0xff));
}

inline void append_be_double(std::vector<char> &out, double v) {
  std::uint64_t u;
  std::memcpy(&u, &v, 8);
  for (int shift = 56; shift >= 0; shift -= 8)
    out.push_back(static_cast<char>((u >> shift) & 0xff));
}

inline void gzwrite_bytes(const std::string &path,
                          const std::vector<char> &bytes) {
  gzFile gz = gzopen(path.c_str(), "wb");
  if (!gz)
    throw std::runtime_error("gzwrite_bytes: cannot open " + path);
  if (!bytes.empty())
    gzwrite(gz, bytes.data(), static_cast<unsigned>(bytes.size()));
  gzclose(gz);
}

// Write a minimal 2-D FITS image, gzipped, with big-endian pixel data.
// `raw` is supplied directly so tests can control exact integer values;
// floating-point images are encoded from `raw` as bit patterns when bitpix is
// negative (see the helpers below).
struct SyntheticFits {
  int bitpix = -32;
  int naxis1 = 2;
  int naxis2 = 2;
  double bscale = 1.0;
  double bzero = 0.0;
  std::vector<double> values; // physical values written for float bitpix
  std::vector<double> raw;    // raw integer values for integer bitpix
  bool add_end = true;
  int truncate_bytes = 0;
};

inline void write_synthetic_fits(const std::string &path,
                                 const SyntheticFits &s) {
  std::vector<std::string> cards;
  cards.push_back(fits_card("SIMPLE", "                   T"));
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%20d", s.bitpix);
  cards.push_back(fits_card("BITPIX", buf));
  cards.push_back(fits_card("NAXIS", "                   2"));
  std::snprintf(buf, sizeof(buf), "%20d", s.naxis1);
  cards.push_back(fits_card("NAXIS1", buf));
  std::snprintf(buf, sizeof(buf), "%20d", s.naxis2);
  cards.push_back(fits_card("NAXIS2", buf));
  std::snprintf(buf, sizeof(buf), "%20.10E", s.bscale);
  cards.push_back(fits_card("BSCALE", buf));
  std::snprintf(buf, sizeof(buf), "%20.10E", s.bzero);
  cards.push_back(fits_card("BZERO", buf));
  if (s.add_end)
    cards.push_back(fits_card("END", ""));

  std::vector<char> bytes;
  for (const std::string &c : cards)
    bytes.insert(bytes.end(), c.begin(), c.end());
  const std::size_t header_bytes = s.add_end ? 2880 : bytes.size();
  if (s.add_end)
    while (bytes.size() < header_bytes)
      bytes.push_back(' ');

  const std::size_t npix =
      static_cast<std::size_t>(s.naxis1) * static_cast<std::size_t>(s.naxis2);
  if (s.bitpix == -32) {
    for (std::size_t k = 0; k < npix; ++k)
      append_be_float(bytes, static_cast<float>(s.values.at(k)));
  } else if (s.bitpix == -64) {
    for (std::size_t k = 0; k < npix; ++k)
      append_be_double(bytes, s.values.at(k));
  } else if (s.bitpix == 16) {
    for (std::size_t k = 0; k < npix; ++k)
      append_be16(bytes, static_cast<std::int16_t>(s.raw.at(k)));
  } else if (s.bitpix == 32) {
    for (std::size_t k = 0; k < npix; ++k)
      append_be32(bytes, static_cast<std::int32_t>(s.raw.at(k)));
  } else {
    for (std::size_t k = 0; k < npix; ++k)
      bytes.push_back(static_cast<char>(0));
  }

  if (s.truncate_bytes > 0)
    bytes.resize(bytes.size() - static_cast<std::size_t>(s.truncate_bytes));

  gzwrite_bytes(path, bytes);
}

} // namespace pfstest
