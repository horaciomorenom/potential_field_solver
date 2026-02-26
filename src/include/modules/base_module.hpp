#pragma once
#include "structs.hpp"

// ---------------------------------------------------------------------------
// SimModule: abstract base for every stage in the simulation pipeline.
//
// To add a new module:
//   1. Create MyModule.hpp / MyModule.cpp in src/modules/
//   2. Inherit from SimModule and implement execute()
//   3. Add MyModule.cpp to src/CMakeLists.txt
//   4. Register it in the factory in executables/potential_solver.cpp
//   5. Add its name to namelist.txt under "modules"
// ---------------------------------------------------------------------------
class SimModule {
public:
    virtual ~SimModule() = default;

    // Called once per pipeline run. Reads/writes SimState in place.
    virtual void execute(const RunConfig& cfg, SimState& state) = 0;
};
