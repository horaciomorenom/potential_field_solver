#include "modules/magnetogram_module.hpp"
#include <cmath>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>
#include <zlib.h>

// ---------------------------------------------------------------------------
// MagnetogramModule: reads a gzipped FITS magnetogram and builds a
// uniform_cos_theta grid whose dimensions match the FITS image.
//
// The FITS data uses a Cylindrical Equal-Area (CEA) projection — uniform in
// sine-latitude — which maps directly to uniform_cos_theta (sin(lat) =
// cos(theta)), so no interpolation is needed: each pixel maps 1:1.
// ---------------------------------------------------------------------------

// Read the full decompressed content of a gzipped file via zlib.
static std::vector<char> read_gzipped(const std::string& path) {
    gzFile gz = gzopen(path.c_str(), "rb");
    if (!gz)
        throw std::runtime_error("MagnetogramModule: cannot open " + path);

    std::vector<char> buf;
    char tmp[8192];
    int n;
    while ((n = gzread(gz, tmp, sizeof(tmp))) > 0)
        buf.insert(buf.end(), tmp, tmp + n);
    if (n < 0) {
        gzclose(gz);
        throw std::runtime_error("MagnetogramModule: zlib read error on " + path);
    }
    gzclose(gz);
    return buf;
}

// Parse an integer value from a FITS header keyword.  Returns 0 if not found.
static int fits_header_int(const std::vector<char>& data, const char* keyword) {
    // FITS header is ASCII, 80-char fixed-width records.
    // Search for "KEYWORDxx= " pattern.
    std::string key(keyword);
    for (size_t offset = 0; offset + 80 <= data.size(); offset += 80) {
        if (std::strncmp(&data[offset], keyword, key.size()) == 0) {
            // Value starts after '='
            const char* eq = static_cast<const char*>(
                std::memchr(&data[offset], '=', 80));
            if (eq)
                return std::atoi(eq + 1);
        }
    }
    return 0;
}

// Find the byte offset where the FITS data block begins (after all header
// blocks).  FITS headers are padded to multiples of 2880 bytes.
static size_t fits_data_offset(const std::vector<char>& data) {
    // Scan 80-char records for the END keyword.
    for (size_t offset = 0; offset + 80 <= data.size(); offset += 80) {
        if (std::strncmp(&data[offset], "END", 3) == 0 &&
            (data[offset + 3] == ' ' || offset + 3 >= data.size())) {
            // Data starts at the next 2880-byte boundary.
            size_t block_end = ((offset / 2880) + 1) * 2880;
            return block_end;
        }
    }
    throw std::runtime_error("MagnetogramModule: FITS END keyword not found");
}

// Determine the FITS BITPIX byte size (absolute value / 8).
static int fits_header_bitpix(const std::vector<char>& data) {
    int bp = fits_header_int(data, "BITPIX");
    return std::abs(bp);
}

// Decode a big-endian IEEE-754 32-bit float.
static float decode_float_be(const char* p) {
    unsigned char b[4] = {
        static_cast<unsigned char>(p[0]),
        static_cast<unsigned char>(p[1]),
        static_cast<unsigned char>(p[2]),
        static_cast<unsigned char>(p[3])
    };
    float val;
    std::memcpy(&val, b, 4);
    // If this machine is little-endian, byte-swap.
#if __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
    unsigned char* v = reinterpret_cast<unsigned char*>(&val);
    std::swap(v[0], v[3]);
    std::swap(v[1], v[2]);
#endif
    return val;
}

// Decode a big-endian IEEE-754 64-bit double.
static double decode_double_be(const char* p) {
    double val;
    std::memcpy(&val, p, 8);
#if __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
    unsigned char* v = reinterpret_cast<unsigned char*>(&val);
    std::swap(v[0], v[7]);
    std::swap(v[1], v[6]);
    std::swap(v[2], v[5]);
    std::swap(v[3], v[4]);
#endif
    return val;
}

// Decode a big-endian 16-bit signed integer.
static int16_t decode_int16_be(const char* p) {
    uint16_t raw = (static_cast<uint16_t>(static_cast<unsigned char>(p[0])) << 8) |
                    static_cast<uint16_t>(static_cast<unsigned char>(p[1]));
    return static_cast<int16_t>(raw);
}

// Decode a big-endian 32-bit signed integer.
static int32_t decode_int32_be(const char* p) {
    uint32_t raw = (static_cast<uint32_t>(static_cast<unsigned char>(p[0])) << 24) |
                   (static_cast<uint32_t>(static_cast<unsigned char>(p[1])) << 16) |
                   (static_cast<uint32_t>(static_cast<unsigned char>(p[2])) << 8)  |
                    static_cast<uint32_t>(static_cast<unsigned char>(p[3]));
    return static_cast<int32_t>(raw);
}

void MagnetogramModule::execute(const RunConfig& cfg, SimState& state) {
    if (cfg.magnetogram_file.empty())
        throw std::runtime_error("MagnetogramModule: magnetogram_file not set");

    // 1. Read & decompress
    auto data = read_gzipped(cfg.magnetogram_file);

    // 2. Parse FITS header
    const int Nphi   = fits_header_int(data, "NAXIS1");
    const int Ntheta = fits_header_int(data, "NAXIS2");
    if (Nphi <= 0 || Ntheta <= 0)
        throw std::runtime_error("MagnetogramModule: invalid FITS dimensions");

    const int bitpix      = fits_header_int(data, "BITPIX");
    const int bytes_per   = std::abs(bitpix) / 8;
    const size_t data_off = fits_data_offset(data);
    const size_t expected  = data_off + static_cast<size_t>(Ntheta) * Nphi * bytes_per;
    if (data.size() < expected)
        throw std::runtime_error("MagnetogramModule: FITS file too short");

    // 3. Build uniform_cos_theta grid (same math as LatLonGridModule)
    const int N = Ntheta * Nphi;
    state.point_count = N;
    state.x.resize(N);
    state.y.resize(N);
    state.z.resize(N);
    state.areas.resize(N);
    state.potential.assign(N, 0.0);
    state.grad_r.assign(N, 0.0);
    state.grad_phi.assign(N, 0.0);
    state.grad_theta.assign(N, 0.0);

    const double dphi  = 2.0 * M_PI / Nphi;
    const double d_cos = 2.0 / Ntheta;
    const double area  = d_cos * dphi;

    for (int i = 0; i < Ntheta; ++i) {
        const double cos_theta = 1.0 - (i + 0.5) * d_cos;
        const double sin_theta = std::sqrt(std::max(0.0, 1.0 - cos_theta * cos_theta));

        // FITS row index: south-to-north → reverse for north-to-south grid
        const int fits_row = Ntheta - 1 - i;

        for (int j = 0; j < Nphi; ++j) {
            const double phi = j * dphi;
            const int idx    = i * Nphi + j;

            state.x[idx]     = sin_theta * std::cos(phi);
            state.y[idx]     = sin_theta * std::sin(phi);
            state.z[idx]     = cos_theta;
            state.areas[idx] = area;

            // 4. Direct copy from FITS pixel to grad_r
            const size_t pixel_off = data_off +
                (static_cast<size_t>(fits_row) * Nphi + j) * bytes_per;

            if (bitpix == -32) {
                state.grad_r[idx] = decode_float_be(&data[pixel_off]);
            } else if (bitpix == -64) {
                state.grad_r[idx] = decode_double_be(&data[pixel_off]);
            } else if (bitpix == 16) {
                state.grad_r[idx] = decode_int16_be(&data[pixel_off]);
            } else if (bitpix == 32) {
                state.grad_r[idx] = decode_int32_be(&data[pixel_off]);
            } else {
                throw std::runtime_error(
                    "MagnetogramModule: unsupported BITPIX = " + std::to_string(bitpix));
            }
        }
    }
}
