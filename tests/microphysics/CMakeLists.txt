cm1k_add_test(morrison_tests SOURCES morrison_tests.cpp)
target_compile_definitions(morrison_tests PRIVATE CM1K_MORRISON_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/data")

# morrison_check compares the Morrison port with per-routine Fortran dumps and
# times it (see its header).
add_executable(morrison_check morrison_check.cpp)
target_link_libraries(morrison_check PRIVATE cm1k cm1k_testing)
