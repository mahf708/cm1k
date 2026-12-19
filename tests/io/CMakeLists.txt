if (CM1K_ENABLE_PNETCDF)
  cm1k_add_test(restart_tests SOURCES restart_tests.cpp MPI_RANKS 1 4 3)
endif()
