include(EkatCreateUnitTest)

# cm1k_add_test(<name> SOURCES ... [LIBS ...] [THREADS ...] [EXE_ARGS ...]
#               [MPI_RANKS first last [step]])     # `1 4` runs with 1, 2, 3 and 4 ranks
#   Catch2 unit test linked against cm1k. Tests that need Fortran reference
#   dumps use $CM1K_REF_DIR, defaulting to the CMake cache variable of the
#   same name, and are skipped (with a warning) when neither is set.
function(cm1k_add_test name)
  cmake_parse_arguments(T "" "" "SOURCES;LIBS;THREADS;LABELS;EXE_ARGS;MPI_RANKS" ${ARGN})
  set(threads 1)
  if (T_THREADS)
    set(threads ${T_THREADS})
  endif()
  set(exe_args)
  if (T_EXE_ARGS)
    set(exe_args EXE_ARGS ${T_EXE_ARGS})
  endif()
  set(ranks)
  if (T_MPI_RANKS)
    set(ranks MPI_RANKS ${T_MPI_RANKS})
  endif()
  EkatCreateUnitTest(${name}
    SOURCES ${T_SOURCES}
    LIBS cm1k cm1k_testing ${T_LIBS}
    THREADS ${threads}
    LABELS cm1k ${T_LABELS}
    ${exe_args} ${ranks}
    COMPILER_CXX_DEFS CM1K_DEFAULT_REF_DIR="${CM1K_REF_DIR}" CM1K_DEFAULT_CASES_DIR="${CMAKE_SOURCE_DIR}/cases"
                      CM1K_TEST_SHARE_DIR="${CMAKE_SOURCE_DIR}/tests/share")
endfunction()

add_library(cm1k_testing INTERFACE)
target_include_directories(cm1k_testing INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/share)

# Every subdirectory with a CMakeLists.txt is a test group.
file(GLOB children RELATIVE ${CMAKE_CURRENT_SOURCE_DIR} ${CMAKE_CURRENT_SOURCE_DIR}/*)
list(SORT children)
foreach(child ${children})
  if (IS_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/${child} AND EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/${child}/CMakeLists.txt)
    add_subdirectory(${child})
  endif()
endforeach()

find_package(Python3 3.9 COMPONENTS Interpreter QUIET)
if (Python3_FOUND)
  # python3 is looked up when the test runs: GPU CI configures on one machine and tests on another, with Python elsewhere
  add_test(NAME check_private_inputs COMMAND env python3 ${CMAKE_SOURCE_DIR}/scripts/test_check_private_inputs.py)
  add_test(NAME iop2cm1k COMMAND env python3 ${CMAKE_SOURCE_DIR}/scripts/iop/test_iop2cm1k.py)
  add_test(NAME astex_make_case COMMAND env python3 ${CMAKE_SOURCE_DIR}/scripts/astex/test_make_case.py)
  set_tests_properties(iop2cm1k astex_make_case PROPERTIES SKIP_RETURN_CODE 77)   # without numpy and scipy
endif()
