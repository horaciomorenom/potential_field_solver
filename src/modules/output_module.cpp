#include "modules/output_module.hpp"
#include "grid3d.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>

// Write one shell (radius radii[k]) as a standalone CSV in the existing
// surface format, so every downstream plotting/comparison script works on it
// unchanged. Coordinates and areas are the physical ones at radius r:
// x -> r*x, area -> r^2*area.
//
// The grad_r / grad_phi / grad_theta COLUMNS carry the magnetic field
// components. Their source depends on what ran:
//
//   * with b_field (or exact_tangential_field), state.b_* holds B on every
//     shell and is written as-is -- shell 0 included, where b_r is the
//     computed B_r rather than the prescribed boundary data;
//   * otherwise they fall back to the surface-only state.grad_*, which exist
//     on shell 0 only and are written as zero above it.
//
// The column NAMES are unchanged either way, so no plotting script needs to
// know which path produced the file.
static void write_shell(const std::string &path, const SimState &state, int k) {
  std::ofstream f(path);
  if (!f.is_open())
    throw std::runtime_error("Cannot open output file: " + path);

  const int N = state.n_surface;
  const double r = state.radii[k];
  const double r2 = r * r;
  const bool surface = (k == 0);

  // max_digits10 (17) guarantees every double round-trips exactly through the
  // CSV. The former 10 was not enough for verification: off the source surface
  // the solver is accurate to ~1e-15 relative, so the printed values saturated
  // and convergence studies bottomed out on print quantisation rather than on
  // the solver's real error.
  f << std::scientific << std::setprecision(std::numeric_limits<double>::max_digits10);
  // The potential vector is empty when the pipeline skips the `potential`
  // module -- which b_field makes possible, since it needs only the surface
  // sources. Guard it like the field arrays rather than indexing into nothing.
  const bool have_psi = !state.potential.empty();

  f << "x,y,z,area,potential,grad_r,grad_phi,grad_theta\n";
  for (int i = 0; i < N; ++i) {
    const std::size_t t = idx3(k, i, N);
    f << r * state.x[i] << "," << r * state.y[i] << ","
      << (state.z.empty() ? 0.0 : r * state.z[i]) << ","
      << (state.areas.empty() ? 0.0 : r2 * state.areas[i]) << ","
      << (have_psi ? state.potential[t] : 0.0) << ","
      << (!state.b_r.empty()
              ? state.b_r[t]
              : (surface && !state.grad_r.empty() ? state.grad_r[i] : 0.0))
      << ","
      << (!state.b_phi.empty()
              ? state.b_phi[t]
              : (surface && !state.grad_phi.empty() ? state.grad_phi[i] : 0.0))
      << ","
      << (!state.b_theta.empty() ? state.b_theta[t]
                                 : (surface && !state.grad_theta.empty()
                                        ? state.grad_theta[i]
                                        : 0.0))
      << "\n";
  }
}

void OutputModule::execute(const RunConfig &cfg, SimState &state) {
  if (!cfg.write_output)
    return;

  // Create the output file's parent directory if it doesn't exist, so namelists
  // can target subdirectories (e.g. outputs/solver/ico.csv) without a manual
  // mkdir. std::ofstream itself will not create missing parent directories.
  const std::filesystem::path out(cfg.output_file);
  auto parent = out.parent_path();
  if (!parent.empty())
    std::filesystem::create_directories(parent);

  // Single shell: write exactly the file the namelist asked for, byte-for-byte
  // as before the radial extension.
  if (state.n_radial <= 1) {
    write_shell(cfg.output_file, state, 0);
    std::cout << "Output written to " << cfg.output_file << "\n";
    return;
  }

  // Multiple shells: one CSV per shell, <stem>_r000<ext>, _r001, ... plus a
  // manifest listing "<k> <r_k> <filename>" for driver scripts.
  const std::filesystem::path stem = parent / out.stem();
  const std::string ext = out.extension().string();

  for (int k = 0; k < state.n_radial; ++k) {
    std::ostringstream name;
    name << stem.string() << "_r" << std::setw(3) << std::setfill('0') << k
         << ext;
    write_shell(name.str(), state, k);
  }

  const std::string manifest_path = stem.string() + "_shells.txt";
  std::ofstream m(manifest_path);
  if (!m.is_open())
    throw std::runtime_error("Cannot open shell manifest: " + manifest_path);
  m << "# k  radius  file\n"
    << std::scientific
    << std::setprecision(std::numeric_limits<double>::max_digits10);
  for (int k = 0; k < state.n_radial; ++k) {
    std::ostringstream name;
    name << stem.string() << "_r" << std::setw(3) << std::setfill('0') << k
         << ext;
    m << k << " " << state.radii[k] << " " << name.str() << "\n";
  }

  std::cout << state.n_radial << " shells written to " << stem.string()
            << "_r***" << ext << " (manifest: " << manifest_path << ")\n";
}
