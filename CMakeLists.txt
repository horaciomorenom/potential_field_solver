cmake_minimum_required(VERSION 3.19)
project(PotentialFieldSolver VERSION 1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Emit compile_commands.json so clangd (LSP) can resolve include paths and
# cross-file types. clangd auto-discovers it under build/.
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Default to Release build (keeps CMake's default Release flags: -O3 -DNDEBUG)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

# CPU tuning. Empty = portable generic build (laptop default). Set to a GCC
# -march value to target a specific microarchitecture, e.g.:
#   "native"           - tune for the build machine's own CPU
#   "skylake-avx512"   - U-M Great Lakes standard nodes (Xeon Gold 6154)
# Pinning an explicit arch (rather than "native") is preferred on clusters
# where you compile on a login node but run on compute nodes.
set(CPU_ARCH "" CACHE STRING "Target CPU microarchitecture for -march (empty = generic)")

# Kokkos integration: prefer an installed Kokkos package; fall back to
# FetchContent when PFS_USE_FETCHCONTENT_KOKKOS is ON.
option(PFS_USE_FETCHCONTENT_KOKKOS "Fetch Kokkos via FetchContent if not found" ON)
set(PFS_KOKKOS_VERSION "4.5.01" CACHE STRING "Kokkos git tag to fetch when using FetchContent")

# On macOS with Apple Clang, provide the Homebrew libomp shim if Kokkos OpenMP
# is requested and CMake's default find_package(OpenMP) would fail.
if(APPLE AND Kokkos_ENABLE_OPENMP)
  find_package(OpenMP QUIET)
  if(NOT OpenMP_CXX_FOUND)
    execute_process(COMMAND brew --prefix libomp
                    OUTPUT_VARIABLE LIBOMP_PREFIX
                    OUTPUT_STRIP_TRAILING_WHITESPACE
                    ERROR_QUIET)
    if(LIBOMP_PREFIX)
      set(OpenMP_CXX_FLAGS "-Xpreprocessor -fopenmp -I${LIBOMP_PREFIX}/include" CACHE STRING "" FORCE)
      set(OpenMP_CXX_LIB_NAMES "omp" CACHE STRING "" FORCE)
      set(OpenMP_omp_LIBRARY "${LIBOMP_PREFIX}/lib/libomp.dylib" CACHE FILEPATH "" FORCE)
    endif()
  endif()
endif()

find_package(Kokkos QUIET)
if(NOT Kokkos_FOUND)
  if(PFS_USE_FETCHCONTENT_KOKKOS)
    include(FetchContent)
    set(Kokkos_ENABLE_TESTS OFF CACHE BOOL "" FORCE)
    set(Kokkos_ENABLE_EXAMPLES OFF CACHE BOOL "" FORCE)
    FetchContent_Declare(
      kokkos
      GIT_REPOSITORY https://github.com/kokkos/kokkos.git
      GIT_TAG ${PFS_KOKKOS_VERSION}
      GIT_SHALLOW TRUE
    )
    FetchContent_MakeAvailable(kokkos)
  else()
    find_package(Kokkos REQUIRED)
  endif()
endif()

# Generate config header (version info available in source)
configure_file(config.h.in config.h)

# CTest wiring. Defines the standard BUILD_TESTING option (ON by default) and
# calls enable_testing(); tests/ registers one CTest entry per suite.
#   ctest --test-dir build --output-on-failure
include(CTest)

add_subdirectory(src)
add_subdirectory(executables)

if(BUILD_TESTING)
  add_subdirectory(tests)
endif()
