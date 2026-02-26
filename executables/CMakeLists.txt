foreach(exec potential_solver)
    add_executable(${exec} ${exec}.cpp)
    target_link_libraries(${exec} PRIVATE PotentialFieldSolver)
    target_include_directories(${exec} PRIVATE ${CMAKE_SOURCE_DIR}/src/include)
endforeach()

# Add new executables here following the same pattern:
# add_executable(my_solver my_solver.cpp)
# target_link_libraries(my_solver PRIVATE PotentialFieldSolver)
# target_include_directories(my_solver PRIVATE ${CMAKE_SOURCE_DIR}/src/include)
