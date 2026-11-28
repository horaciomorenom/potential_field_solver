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
