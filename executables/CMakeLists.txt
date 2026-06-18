foreach(exec potential_solver)
    add_executable(${exec} ${exec}.cpp)
    # Include dirs come transitively from the PUBLIC library target.
    target_link_libraries(${exec} PRIVATE PotentialFieldSolver)
endforeach()

# Add new executables here following the same pattern:
# add_executable(my_solver my_solver.cpp)
# target_link_libraries(my_solver PRIVATE PotentialFieldSolver)
