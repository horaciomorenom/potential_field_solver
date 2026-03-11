#pragma once
#include <string>
#include <vector>

// Parsed FITS image data (2-D, single HDU).
struct FitsImage {
    int Nphi   = 0;  // NAXIS1 (columns = longitude)
    int Ntheta = 0;  // NAXIS2 (rows    = latitude)
    // Pixel values in FITS row-major order (south-to-north for CEA).
    std::vector<double> pixels;
};

// Read a gzipped FITS file and return the image data.
FitsImage read_fits_gz(const std::string& path);
