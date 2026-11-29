add_library(PotentialFieldSolver
    io_utils.cpp
    sphere_utils.cpp
    modules/latlon_grid_module.cpp
    modules/radial_grid_module.cpp
    modules/icos_grid_module.cpp
    modules/potential_module.cpp
    modules/output_module.cpp
    modules/boundary_conds_module.cpp
    modules/exact_potential_module.cpp
    modules/magnetogram_module.cpp
    modules/magnetogram_interp_module.cpp
    modules/b_field_module.cpp
    modules/exact_tangential_field_module.cpp
    modules/fieldline_module.cpp
    fits_utils.cpp
    # Add new module .cpp files here
)

find_package(ZLIB REQUIRED)

target_include_directories(PotentialFieldSolver PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/include
    ${CMAKE_BINARY_DIR}   # for config.h
)

if(CPU_ARCH)
    target_compile_options(PotentialFieldSolver PUBLIC
        $<$<CONFIG:Release>:-march=${CPU_ARCH}>)
endif()

target_link_libraries(PotentialFieldSolver PUBLIC
    ZLIB::ZLIB
    Kokkos::kokkos
)
