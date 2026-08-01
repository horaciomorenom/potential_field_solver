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
    modules/tangential_field_module.cpp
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

# OpenMP: native detection works for GCC/Intel on HPC. Apple Clang has no
# built-in OpenMP, so fall back to the Homebrew libomp shim only there.
find_package(OpenMP)
if(NOT OpenMP_CXX_FOUND AND APPLE)
    execute_process(COMMAND brew --prefix libomp
                    OUTPUT_VARIABLE LIBOMP_PREFIX
                    OUTPUT_STRIP_TRAILING_WHITESPACE)
    set(OpenMP_CXX_FLAGS "-Xpreprocessor -fopenmp -I${LIBOMP_PREFIX}/include")
    set(OpenMP_CXX_LIB_NAMES "omp")
    set(OpenMP_omp_LIBRARY "${LIBOMP_PREFIX}/lib/libomp.dylib")
    find_package(OpenMP REQUIRED)
endif()

if(CPU_ARCH)
    target_compile_options(PotentialFieldSolver PUBLIC
        $<$<CONFIG:Release>:-march=${CPU_ARCH}>)
endif()

target_link_libraries(PotentialFieldSolver PUBLIC
    ZLIB::ZLIB
    OpenMP::OpenMP_CXX
)
