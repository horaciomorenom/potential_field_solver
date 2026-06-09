cmake_minimum_required(VERSION 3.16)
project(PotentialFieldSolver VERSION 1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Emit compile_commands.json so clangd (LSP) can resolve include paths and
# cross-file types. clangd auto-discovers it under build/.
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Default to Release build
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

set(CMAKE_CXX_FLAGS_RELEASE "-O3")
set(CMAKE_CXX_FLAGS_DEBUG   "-g -O0")

# Generate config header (version info available in source)
configure_file(config.h.in config.h)

add_subdirectory(src)
add_subdirectory(executables)
