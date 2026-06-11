#include "modules/icos_grid_module.hpp"
#include "sphere_utils.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>

// Returns the index of an already-created midpoint between vertices iv1 and
// iv2, or -1 if it hasn't been created yet.
static int find_midpoint(const std::vector<std::array<int, 2>> &parents,
                         int curr_count, int iv1, int iv2) {
  int lo = std::min(iv1, iv2), hi = std::max(iv1, iv2);
  for (int i = 0; i < curr_count; ++i) {
    if (parents[i][0] == lo && parents[i][1] == hi)
      return i;
  }
  return -1;
}

// Helper function to generate filename based on grid level
static std::string get_grid_filename(int levels) {
  return "grids/ico/ico_" + std::to_string(levels) + ".csv";
}

// Helper function to check if grid file exists
static bool grid_file_exists(int levels) {
  std::string filename = get_grid_filename(levels);
  std::ifstream file(filename);
  return file.good();
}

// Helper function to load precomputed grid from CSV
static void load_precomputed_grid(int levels, SimState &state) {
  std::string filename = get_grid_filename(levels);
  std::ifstream file(filename);
  if (!file.is_open()) {
    throw std::runtime_error("Cannot open precomputed grid file: " + filename);
  }

  // Skip header line
  std::string header;
  std::getline(file, header);

  // Read data
  int point_count = 10 * static_cast<int>(std::pow(4, levels - 1)) + 2;
  state.x.resize(point_count);
  state.y.resize(point_count);
  state.z.resize(point_count);
  state.areas.resize(point_count);
  
  std::string line;
  int i = 0;
  while (std::getline(file, line) && i < point_count) {
    // Parse CSV line: x,y,z,area
    size_t pos1 = line.find(',');
    size_t pos2 = line.find(',', pos1 + 1);
    size_t pos3 = line.find(',', pos2 + 1);
    
    state.x[i] = std::stod(line.substr(0, pos1));
    state.y[i] = std::stod(line.substr(pos1 + 1, pos2 - pos1 - 1));
    state.z[i] = std::stod(line.substr(pos2 + 1, pos3 - pos2 - 1));
    state.areas[i] = std::stod(line.substr(pos3 + 1));
    i++;
  }
  
  state.point_count = point_count;
  // Initialize potential and gradient arrays
  state.potential.assign(point_count, 0.0);
  state.grad_r.assign(point_count, 0.0);
  state.grad_phi.assign(point_count, 0.0);
  state.grad_theta.assign(point_count, 0.0);
}

// Helper function to save computed grid to CSV
static void save_computed_grid(int levels, const SimState &state) {
  std::string filename = get_grid_filename(levels);
  
  // Create directory if it doesn't exist
  auto parent = std::filesystem::path(filename).parent_path();
  if (!parent.empty())
    std::filesystem::create_directories(parent);
  
  std::ofstream file(filename);
  if (!file.is_open()) {
    throw std::runtime_error("Cannot open file for saving grid: " + filename);
  }

  // Write header
  file << "x,y,z,area\n";
  
  // Write data
  for (int i = 0; i < state.point_count; ++i) {
    file << state.x[i] << "," << state.y[i] << "," << state.z[i] << "," << state.areas[i] << "\n";
  }
}

void IcosGridModule::execute(const RunConfig &cfg, SimState &state) {
  const int levels = cfg.icos_levels;
  if (levels < 1)
    throw std::runtime_error("IcosGridModule: icos_levels must be >= 1, got " +
                             std::to_string(levels));
  
  // Check if precomputed grid exists
  if (grid_file_exists(levels)) {
    std::cout << "Loading precomputed grid for level " << levels << "...\n";
    load_precomputed_grid(levels, state);
    return;
  }

  const int N = 10 * static_cast<int>(std::pow(4, levels - 1)) + 2;
  const int tri_count = 2 * (N - 2);

  // Allocate coordinate and area arrays
  std::vector<double> xco(N, 0), yco(N, 0), zco(N, 0), areas(N, 0);

  // Track which two original vertices each new point bisects
  std::vector<std::array<int, 2>> parents(N, {-1, -1});

  // --- 12 vertices of the regular icosahedron ---
  const double phi = (1.0 + std::sqrt(5.0)) / 2.0;
  const double pn = std::sqrt(1.0 + phi * phi);
  const double ipn = 1.0 / pn;
  const double ppn = phi / pn;

  xco[0] = 0;
  yco[0] = ipn;
  zco[0] = ppn;
  xco[1] = 0;
  yco[1] = -ipn;
  zco[1] = ppn;
  xco[2] = 0;
  yco[2] = ipn;
  zco[2] = -ppn;
  xco[3] = 0;
  yco[3] = -ipn;
  zco[3] = -ppn;
  xco[4] = ipn;
  yco[4] = ppn;
  zco[4] = 0;
  xco[5] = ipn;
  yco[5] = -ppn;
  zco[5] = 0;
  xco[6] = -ipn;
  yco[6] = ppn;
  zco[6] = 0;
  xco[7] = -ipn;
  yco[7] = -ppn;
  zco[7] = 0;
  xco[8] = ppn;
  yco[8] = 0;
  zco[8] = ipn;
  xco[9] = ppn;
  yco[9] = 0;
  zco[9] = -ipn;
  xco[10] = -ppn;
  yco[10] = 0;
  zco[10] = ipn;
  xco[11] = -ppn;
  yco[11] = 0;
  zco[11] = -ipn;

  // --- 20 base triangles (CCW winding) ---
  // Each entry: {v0, v1, v2}
  using Tri = std::array<int, 3>;
  std::vector<std::vector<Tri>> tris(levels);
  tris[0] = {{0, 1, 8},  {0, 10, 1}, {0, 4, 6},  {0, 8, 4},   {0, 6, 10},
             {1, 7, 5},  {1, 5, 8},  {1, 10, 7}, {2, 9, 3},   {2, 3, 11},
             {2, 6, 4},  {2, 4, 9},  {2, 11, 6}, {3, 5, 7},   {3, 9, 5},
             {3, 7, 11}, {4, 8, 9},  {5, 9, 8},  {6, 11, 10}, {7, 10, 11}};

  int curr = 12; // next free vertex index

  // --- Iterative refinement ---
  for (int lev = 0; lev < levels - 1; ++lev) {
    int old_count = static_cast<int>(tris[lev].size());
    tris[lev + 1].resize(4 * old_count);

    for (int j = 0; j < old_count; ++j) {
      int iv1 = tris[lev][j][0];
      int iv2 = tris[lev][j][1];
      int iv3 = tris[lev][j][2];

      // Midpoints, projected back onto the sphere
      auto mid = [&](int a, int b) -> int {
        int idx = find_midpoint(parents, curr, a, b);
        if (idx != -1)
          return idx;
        idx = curr++;
        std::vector<double> mp = {0.5 * (xco[a] + xco[b]),
                                  0.5 * (yco[a] + yco[b]),
                                  0.5 * (zco[a] + zco[b])};
        project_to_sphere(mp, 1.0);
        xco[idx] = mp[0];
        yco[idx] = mp[1];
        zco[idx] = mp[2];
        parents[idx] = {std::min(a, b), std::max(a, b)};
        return idx;
      };

      int iv12 = mid(iv1, iv2);
      int iv23 = mid(iv2, iv3);
      int iv31 = mid(iv3, iv1);

      tris[lev + 1][4 * j + 0] = {iv1, iv12, iv31};
      tris[lev + 1][4 * j + 1] = {iv2, iv23, iv12};
      tris[lev + 1][4 * j + 2] = {iv3, iv31, iv23};
      tris[lev + 1][4 * j + 3] = {iv12, iv23, iv31};
    }
  }

  // --- Accumulate area from each leaf triangle to its three vertices ---
  const auto &leaf = tris[levels - 1];
  for (int i = 0; i < tri_count; ++i) {
    int a = leaf[i][0], b = leaf[i][1], c = leaf[i][2];
    std::vector<double> v1{xco[a], yco[a], zco[a]};
    std::vector<double> v2{xco[b], yco[b], zco[b]};
    std::vector<double> v3{xco[c], yco[c], zco[c]};
    double area = sphere_tri_area(v1, v2, v3, 1.0);
    areas[a] += area / 3.0;
    areas[b] += area / 3.0;
    areas[c] += area / 3.0;
  }

  // --- Save computed grid to file ---
  SimState temp_state;
  temp_state.point_count = N;
  temp_state.x = xco;
  temp_state.y = yco;
  temp_state.z = zco;
  temp_state.areas = areas;
  save_computed_grid(levels, temp_state);
  
  // --- Write into SimState ---
  state.point_count = N;
  state.x = std::move(xco);
  state.y = std::move(yco);
  state.z = std::move(zco);
  state.areas = std::move(areas);
  state.potential.assign(N, 0.0);
  state.grad_r.assign(N, 0.0);
  state.grad_phi.assign(N, 0.0);
  state.grad_theta.assign(N, 0.0);
}