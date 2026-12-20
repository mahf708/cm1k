set(ranks)
if (CM1K_ENABLE_MPI)
  set(ranks MPI_RANKS 1 4 3)
endif()
cm1k_add_test(rrtmg_tests SOURCES rrtmg_tests.cpp ${ranks})
target_compile_definitions(rrtmg_tests PRIVATE CM1K_RRTMG_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/data")

# rrtmg_check compares RRTMG with per-routine Fortran dumps and times it (see
# its header).
add_executable(rrtmg_check rrtmg_check.cpp)
target_link_libraries(rrtmg_check PRIVATE cm1k cm1k_testing)
