#include "io_utils.hpp"
#include <fstream>
#include <sstream>
#include <stdexcept>

static bool parse_bool(const std::string &v) {
  return v == "true" || v == "True" || v == "1";
}

RunConfig read_namelist(const std::string &filename) {
  RunConfig cfg;
  std::ifstream file(filename);
  if (!file.is_open())
    throw std::runtime_error("Cannot open namelist: " + filename);

  std::string line;
  while (std::getline(file, line)) {
    if (line.empty() || line[0] == '#')
      continue;
    std::istringstream ss(line);
    std::string key;
    ss >> key;

    if (key == "point_count") {
      ss >> cfg.point_count;
    } else if (key == "grid_type") {
      ss >> cfg.grid_type;
    } else if (key == "icos_levels") {
      ss >> cfg.icos_levels;
    } else if (key == "boundary_conditions") {
      ss >> cfg.boundary_conds;
    } else if (key == "write_output") {
      std::string v;
      ss >> v;
      cfg.write_output = parse_bool(v);
    } else if (key == "output_file") {
      ss >> cfg.output_file;
    } else if (key == "magnetogram_file") {
      std::getline(ss >> std::ws, cfg.magnetogram_file);
    } else if (key == "interp_method") {
      ss >> cfg.interp_method;
    } else if (key == "remove_monopole") {
      std::string v;
      ss >> v;
      cfg.remove_monopole = parse_bool(v);
    } else if (key == "n_radial") {
      ss >> cfg.n_radial;
    } else if (key == "r_max") {
      ss >> cfg.r_max;
    } else if (key == "radial_grid_type") {
      ss >> cfg.radial_grid_type;
    } else if (key == "source_surface_radius") {
      ss >> cfg.source_surface_radius;
    } else if (key == "fieldline_eval_mode") {
      ss >> cfg.fieldline_eval_mode;
    } else if (key == "fieldline_seed_mode") {
      ss >> cfg.fieldline_seed_mode;
    } else if (key == "fieldline_seed_file") {
      std::getline(ss >> std::ws, cfg.fieldline_seed_file);
    } else if (key == "fieldline_batch_size") {
      ss >> cfg.fieldline_batch_size;
    } else if (key == "fieldline_write_output") {
      std::string v; ss >> v; cfg.fieldline_write_output = parse_bool(v);
    } else if (key == "fieldline_metrics_file") {
      std::getline(ss >> std::ws, cfg.fieldline_metrics_file);
    } else if (key == "fieldline_diagnostics_file") {
      std::getline(ss >> std::ws, cfg.fieldline_diagnostics_file);
    } else if (key == "fieldline_representative_file") {
      std::getline(ss >> std::ws, cfg.fieldline_representative_file);
    } else if (key == "fieldline_n_theta") {
      ss >> cfg.fieldline_n_theta;
    } else if (key == "fieldline_n_phi") {
      ss >> cfg.fieldline_n_phi;
    } else if (key == "fieldline_n_seeds") {
      ss >> cfg.fieldline_n_seeds;
    } else if (key == "fieldline_r_seed") {
      ss >> cfg.fieldline_r_seed;
    } else if (key == "fieldline_step") {
      ss >> cfg.fieldline_step;
    } else if (key == "fieldline_r_end") {
      ss >> cfg.fieldline_r_end;
    } else if (key == "fieldline_r_max") {
      ss >> cfg.fieldline_r_max;
    } else if (key == "fieldline_max_steps") {
      ss >> cfg.fieldline_max_steps;
    } else if (key == "fieldline_output_file") {
      ss >> cfg.fieldline_output_file;
    } else if (key == "modules") {
      std::string mod;
      while (ss >> mod)
        cfg.modules.push_back(mod);
    }
  }
  return cfg;
}
