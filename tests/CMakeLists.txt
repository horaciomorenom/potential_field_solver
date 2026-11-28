# ---------------------------------------------------------------------------
# C++ test suite (dependency-free harness, see test_framework.hpp).
#
#   cmake --build build
#   ctest --test-dir build --output-on-failure
#   ./build/tests/pfs_tests --suite greens
#   ./build/tests/pfs_tests --list
# ---------------------------------------------------------------------------

add_executable(pfs_tests
  test_main.cpp
  test_greens.cpp
  test_sphere_utils.cpp
  test_io_utils.cpp
  test_grids.cpp
  test_boundary_exact.cpp
  test_fields.cpp
  test_output.cpp
  test_fieldline.cpp
  test_fits.cpp
  test_magnetogram.cpp
  test_integration.cpp
)

target_link_libraries(pfs_tests PRIVATE PotentialFieldSolver)
target_compile_definitions(pfs_tests PRIVATE
  PFS_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
target_include_directories(pfs_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
set_target_properties(pfs_tests PROPERTIES
  CXX_STANDARD 17
  CXX_STANDARD_REQUIRED ON)

# One CTest entry per suite so a failure names the subsystem. The working
# directory is the source root: IcosGridModule reads/writes its cached
# grids/ico/*.csv relative to the process CWD.
set(PFS_TEST_SUITES
  greens
  sphere_utils
  io
  grids
  boundary
  fields
  output
  fieldline
  fits
  magnetogram
  integration
)

foreach(suite IN LISTS PFS_TEST_SUITES)
  add_test(NAME ${suite}
           COMMAND pfs_tests --suite ${suite}
           WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
  set_tests_properties(${suite} PROPERTIES
    TIMEOUT 180
    LABELS "unit")
endforeach()

# ---------------------------------------------------------------------------
# CLI smoke test: runs the real executable through the real module factory and
# namelist parser, then validates the CSV it wrote.
# ---------------------------------------------------------------------------
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/test_output)
configure_file(
  ${CMAKE_CURRENT_SOURCE_DIR}/namelist_smoke.txt.in
  ${CMAKE_BINARY_DIR}/test_output/namelist_smoke.txt
  @ONLY)

add_test(NAME cli_smoke
         COMMAND potential_solver
                 ${CMAKE_BINARY_DIR}/test_output/namelist_smoke.txt
         WORKING_DIRECTORY ${CMAKE_BINARY_DIR})
set_tests_properties(cli_smoke PROPERTIES TIMEOUT 180 LABELS "cli")

add_test(NAME cli_smoke_csv
         COMMAND ${CMAKE_COMMAND}
                 -DCSV=${CMAKE_BINARY_DIR}/test_output/smoke.csv
                 -P ${CMAKE_CURRENT_SOURCE_DIR}/check_csv.cmake)
set_tests_properties(cli_smoke_csv PROPERTIES
  DEPENDS cli_smoke
  LABELS "cli")
