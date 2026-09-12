# Validates the CSV written by the CLI smoke test.
#   cmake -DCSV=<path> -P check_csv.cmake
if(NOT DEFINED CSV)
  message(FATAL_ERROR "check_csv.cmake: CSV not set")
endif()

if(NOT EXISTS "${CSV}")
  message(FATAL_ERROR "cli smoke: expected output was not written: ${CSV}")
endif()

file(READ "${CSV}" content)
string(REPLACE "\n" ";" lines "${content}")
list(LENGTH lines n_lines)
if(n_lines LESS 2)
  message(FATAL_ERROR "cli smoke: ${CSV} has no data rows")
endif()

list(GET lines 0 header)
if(NOT header STREQUAL "x,y,z,area,potential,grad_r,grad_phi,grad_theta")
  message(FATAL_ERROR "cli smoke: unexpected header in ${CSV}: '${header}'")
endif()
