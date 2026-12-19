cmake_minimum_required(VERSION 3.18)

project(CM1K VERSION 0.0.1 LANGUAGES C CXX)

#------------------------------------------------------------------------------
# cm1k: CM1 (UCLA version, mchinita/cm1-ucla) in C++/Kokkos, for GPU giga-LES.
# Design cues from E3SM's EAMxx; built on EKAT (which brings Kokkos).
#------------------------------------------------------------------------------

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if (NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
endif()

option(CM1K_ENABLE_TESTS      "Build cm1k tests" ON)
option(CM1K_DOUBLE_PRECISION  "Real = double (ON) or float (OFF). Production CM1 runs in single precision." ON)
option(CM1K_ENABLE_MPI        "Domain decomposition with MPI" ON)
option(CM1K_GPU_AWARE_MPI     "Pass device buffers to MPI (needs a GPU-aware MPI)" OFF)
# netCDF output. On if MPI is on and the library is found; -D...=ON makes a
# missing library an error.
list(APPEND CMAKE_MODULE_PATH ${CMAKE_CURRENT_SOURCE_DIR}/cmake)
set(_pnetcdf OFF)
if (CM1K_ENABLE_MPI)
  find_package(PnetCDF QUIET)
  set(_pnetcdf ${PnetCDF_FOUND})
endif()
option(CM1K_ENABLE_PNETCDF    "netCDF output through PnetCDF (needs MPI)" ${_pnetcdf})
if (CM1K_ENABLE_PNETCDF)
  if (NOT CM1K_ENABLE_MPI)
    message(FATAL_ERROR "CM1K_ENABLE_PNETCDF needs CM1K_ENABLE_MPI")
  endif()
  find_package(PnetCDF REQUIRED)
else()
  message(STATUS "cm1k: built without PnetCDF, so no netCDF output")
endif()
option(CM1K_DEVICE_FMA        "Let nvcc fuse multiply-adds in device code (faster, but no longer comparable bit for bit)" OFF)
set(CM1K_REF_DIR "" CACHE PATH "Directory with Fortran reference dumps (cm1dump format)")

# Value-safe floating point: we compare against the Fortran bit for bit or to
# round-off, so no FMA contraction and no reassociation (brief, trap 4).
if (CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|IntelLLVM")
  add_compile_options($<$<COMPILE_LANGUAGE:CXX>:-ffp-contract=off>)
endif()
# The same for device code: nvcc contracts a*b+c into FMA by default.
if (Kokkos_ENABLE_CUDA AND NOT CM1K_DEVICE_FMA)
  add_compile_options($<$<COMPILE_LANGUAGE:CXX>:--fmad=false>)
endif()

add_compile_definitions(OMPI_SKIP_MPICXX=1 MPICH_SKIP_MPICXX=1)

#------------------------------------------------------------------------------
# EKAT (and Kokkos, through EKAT's submodule)
#------------------------------------------------------------------------------
if (NOT DEFINED Kokkos_ENABLE_SERIAL)
  set(Kokkos_ENABLE_SERIAL ON CACHE BOOL "")
endif()
set(EKAT_ENABLE_FORTRAN OFF CACHE BOOL "")
set(EKAT_ENABLE_TESTS   OFF CACHE BOOL "")
set(EKAT_ENABLE_KOKKOS  ON  CACHE BOOL "")
set(EKAT_ENABLE_PACK    ON  CACHE BOOL "")
set(EKAT_ENABLE_ALGORITHM ON CACHE BOOL "")
set(EKAT_DISABLE_TPL_WARNINGS ON CACHE BOOL "")
# How ctest starts MPI tests: EKAT's defaults bind each rank to a core of its
# own, which fails on machines with fewer cores than ranks.
set(EKAT_MPI_NP_FLAG "-n" CACHE STRING "mpirun flag for the number of ranks")
set(EKAT_MPI_EXTRA_ARGS "" CACHE STRING "other mpirun options")
add_subdirectory(externals/ekat ${CMAKE_BINARY_DIR}/externals/ekat)
list(APPEND CMAKE_MODULE_PATH ${EKAT_CMAKE_PATH})

add_subdirectory(src)

if (CM1K_ENABLE_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()
