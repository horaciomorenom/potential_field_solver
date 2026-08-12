#include "io_utils.hpp"
#include <fstream>
#include <sstream>
#include <stdexcept>

RunConfig read_namelist(const std::string& filename) {
    RunConfig cfg;
    std::ifstream file(filename);
    if (!file.is_open())
        throw std::runtime_error("Cannot open namelist: " + filename);

    std::string line;
    while (std::getline(file, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream ss(line);
        std::string key;
        ss >> key;

        if      (key == "point_count")          { ss >> cfg.point_count; }
        else if (key == "grid_type")            { ss >> cfg.grid_type; }
        else if (key == "icos_levels")          { ss >> cfg.icos_levels; }
        else if (key == "initial_conditions")   { ss >> cfg.initial_conds; }
        else if (key == "tolerance")            { ss >> cfg.tolerance; }
        else if (key == "max_iterations")       { ss >> cfg.max_iterations; }
        else if (key == "write_output")         { std::string v; ss >> v; cfg.write_output = (v == "true"); }
        else if (key == "output_file")          { ss >> cfg.output_file; }
        else if (key == "magnetogram_file")   { ss >> cfg.magnetogram_file; }
        else if (key == "interp_method")       { ss >> cfg.interp_method; }
        else if (key == "modules") {
            std::string mod;
            while (ss >> mod) cfg.modules.push_back(mod);
        }
    }
    return cfg;
}
