add_library(PotentialFieldSolver
    io_utils.cpp
    sphere_utils.cpp
    modules/latlon_grid_module.cpp
    modules/icos_grid_module.cpp
    modules/potential_module.cpp
    modules/output_module.cpp
    modules/boundary_conds_module.cpp
    modules/exact_potential_module.cpp
    modules/magnetogram_module.cpp
    modules/magnetogram_interp_module.cpp
    modules/tangential_field_module.cpp
    modules/exact_tangential_field_module.cpp
    fits_utils.cpp
    # Add new module .cpp files here
)

find_package(ZLIB REQUIRED)

target_include_directories(PotentialFieldSolver PUBLIC
    ${CMAKE_SOURCE_DIR}/src/include
    ${CMAKE_BINARY_DIR}   # for config.h
)

if(APPLE)
    execute_process(COMMAND brew --prefix libomp
                    OUTPUT_VARIABLE LIBOMP_PREFIX
                    OUTPUT_STRIP_TRAILING_WHITESPACE)
    set(OpenMP_CXX_FLAGS "-Xpreprocessor -fopenmp -I${LIBOMP_PREFIX}/include")
    set(OpenMP_CXX_LIB_NAMES "omp")
    set(OpenMP_omp_LIBRARY "${LIBOMP_PREFIX}/lib/libomp.dylib")
endif()

find_package(OpenMP)

target_link_libraries(PotentialFieldSolver PUBLIC
    ZLIB::ZLIB
    OpenMP::OpenMP_CXX
)

