cm1k_add_test(farray_tests SOURCES farray_tests.cpp)
cm1k_add_test(math_config_tests SOURCES math_config_tests.cpp)
# halo exchange and global sums on one and several ranks
set(ranks)
if (CM1K_ENABLE_MPI)
  set(ranks MPI_RANKS 1 4 3)
endif()
cm1k_add_test(comm_tests SOURCES comm_tests.cpp ${ranks})
cm1k_add_test(big_array_tests SOURCES big_array_tests.cpp)
