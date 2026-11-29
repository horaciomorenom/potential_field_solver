#include "config.h"
#include "io_utils.hpp"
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
#include "structs.hpp"

#include <Kokkos_Core.hpp>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <functional>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <unordered_map>

// ---------------------------------------------------------------------------
// Module factory: maps name strings (from namelist.txt) to constructors.
//
// To register a new module:
//   1. #include its header above
//   2. Add an entry to this map: {"my_module", []{ return
//   make_unique<MyModule>(); }}
// ---------------------------------------------------------------------------
using ModuleFactory =
    std::unordered_map<std::string,
                       std::function<std::unique_ptr<SimModule>()>>;

static ModuleFactory make_factory() {
  return {
      {"latlon_grid", [] { return std::make_unique<LatLonGridModule>(); }},
      {"icos_grid", [] { return std::make_unique<IcosGridModule>(); }},
      {"radial_grid", [] { return std::make_unique<RadialGridModule>(); }},
      {"potential", [] { return std::make_unique<PotentialModule>(); }},
      {"output", [] { return std::make_unique<OutputModule>(); }},
      {"boundary_conds",
       [] { return std::make_unique<BoundaryCondsModule>(); }},
      {"exact_potential",
       [] { return std::make_unique<ExactPotentialModule>(); }},
      {"magnetogram", [] { return std::make_unique<MagnetogramModule>(); }},
      {"magnetogram_interp",
       [] { return std::make_unique<MagnetogramInterpModule>(); }},
      {"b_field", [] { return std::make_unique<BFieldModule>(); }},
      {"exact_tangential_field",
       [] { return std::make_unique<ExactTangentialFieldModule>(); }},
      {"fieldline_trace", [] { return std::make_unique<FieldlineModule>(); }},
      // {"my_module", [] { return std::make_unique<MyModule>(); }},
  };
}

int main(int argc, char *argv[]) {
  Kokkos::ScopeGuard kokkos(argc, argv);
  std::cout << "PotentialFieldSolver v" << PROJECT_VERSION_MAJOR << "."
            << PROJECT_VERSION_MINOR << "\n";

  const std::string namelist = (argc > 1) ? argv[1] : "namelist.txt";
  RunConfig cfg = read_namelist(namelist);

  SimState state;
  auto factory = make_factory();

  // Run the pipeline in the order specified by "modules" in namelist.txt
  auto total_start = std::chrono::steady_clock::now();

  for (const auto &name : cfg.modules) {
    auto it = factory.find(name);
    if (it == factory.end())
      throw std::runtime_error("Unknown module: " + name);
    std::cout << "[" << name << "] ...";
    auto mod_start = std::chrono::steady_clock::now();
    it->second()->execute(cfg, state);
    auto mod_end = std::chrono::steady_clock::now();
    std::chrono::duration<double, std::milli> mod_ms = mod_end - mod_start;
    if (!cfg.fieldline_metrics_file.empty()) {
      std::ofstream metrics(cfg.fieldline_metrics_file, std::ios::app);
      if (!metrics) throw std::runtime_error("Cannot open metrics file");
      metrics << std::setprecision(17) << "{\"type\":\"module\",\"module\":\"" << name
              << "\",\"seconds\":" << mod_ms.count()/1000.0 << "}\n";
    }
    std::cout << " done in " << mod_ms.count() << " ms\n";
  }

  auto total_end = std::chrono::steady_clock::now();
  std::chrono::duration<double, std::milli> total_ms = total_end - total_start;
  std::cout << "\nTotal pipeline time: " << total_ms.count() << " ms\n";

  return 0;
}
