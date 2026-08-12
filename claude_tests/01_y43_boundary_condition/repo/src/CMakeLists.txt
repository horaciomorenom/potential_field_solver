add_library(PotentialFieldSolver
    io_utils.cpp
    sphere_utils.cpp
    modules/grid_module.cpp
    modules/latlon_grid_module.cpp
    modules/icos_grid_module.cpp
    modules/potential_module.cpp
    modules/gradient_module.cpp
    modules/output_module.cpp
    modules/initial_conds_module.cpp
    modules/exact_potential_module.cpp
    modules/magnetogram_module.cpp
    modules/magnetogram_interp_module.cpp
    fits_utils.cpp
    # Add new module .cpp files here
)

find_package(ZLIB REQUIRED)

target_include_directories(PotentialFieldSolver PUBLIC
    ${CMAKE_SOURCE_DIR}/src/include
    ${CMAKE_BINARY_DIR}   # for config.h
)

target_link_libraries(PotentialFieldSolver PUBLIC ZLIB::ZLIB)
