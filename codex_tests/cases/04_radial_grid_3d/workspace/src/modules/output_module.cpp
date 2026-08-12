#include "modules/output_module.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

void OutputModule::execute(const RunConfig &cfg, SimState &state) {
  if (!cfg.write_output)
    return;

  // Create the output file's parent directory if it doesn't exist, so namelists
  // can target subdirectories (e.g. outputs/solver/ico.csv) without a manual
  // mkdir. std::ofstream itself will not create missing parent directories.
  auto parent = std::filesystem::path(cfg.output_file).parent_path();
  if (!parent.empty())
    std::filesystem::create_directories(parent);

  std::ofstream f(cfg.output_file);
  if (!f.is_open())
    throw std::runtime_error("Cannot open output file: " + cfg.output_file);

  f << std::scientific << std::setprecision(10);
  f << "x,y,z,area,potential,grad_r,grad_phi,grad_theta\n";
  for (int i = 0; i < state.point_count; ++i) {
    f << state.x[i] << "," << state.y[i] << ","
      << (state.z.empty() ? 0.0 : state.z[i]) << ","
      << (state.areas.empty() ? 0.0 : state.areas[i]) << ","
      << state.potential[i] << "," << state.grad_r[i] << ","
      << state.grad_phi[i] << "," << state.grad_theta[i] << "\n";
  }
  std::cout << "Output written to " << cfg.output_file << "\n";
}
