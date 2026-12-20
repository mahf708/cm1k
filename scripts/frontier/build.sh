#!/bin/bash
# build.sh <sp|dp> <build dir> [cmake options]: HIP build of cm1k for Frontier. The compiler is ROCm's clang; MPI and PnetCDF are the
# Cray C libraries, so the GNU versions do. libmpi_gtl_hsa makes cray-mpich accept device pointers.
set -e
HERE=$(cd "$(dirname "$0")" && pwd); P=$1; B=$2; shift 2
case $P in sp) D=OFF;; dp) D=ON;; *) echo "first argument: sp or dp"; exit 1;; esac
source "$HERE/env.sh" >/dev/null 2>&1
GTL=${CRAY_MPICH_ROOTDIR:-/opt/cray/pe/mpich/9.1.0}/gtl/lib
nice cmake -S "$HERE/../.." -B "$B" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_COMPILER="$ROCM_PATH/bin/amdclang++" -DCMAKE_C_COMPILER="$ROCM_PATH/bin/amdclang" \
  -DKokkos_ENABLE_HIP=ON -DKokkos_ENABLE_SERIAL=ON -DKokkos_ARCH_AMD_GFX90A=ON -DKokkos_ARCH_ZEN3=ON \
  -DCM1K_DOUBLE_PRECISION=$D -DCM1K_GPU_AWARE_MPI=ON -DCM1K_ENABLE_PNETCDF=ON \
  -DMPI_CXX_COMPILER_INCLUDE_DIRS="$CRAY_MPICH_DIR/include" -DMPI_CXX_HEADER_DIR="$CRAY_MPICH_DIR/include" \
  -DMPI_CXX_LIB_NAMES="mpi;gtl" -DMPI_mpi_LIBRARY="$CRAY_MPICH_DIR/lib/libmpi.so" -DMPI_gtl_LIBRARY="$GTL/libmpi_gtl_hsa.so" \
  -DEKAT_MPIRUN_EXE=srun "-DEKAT_MPI_EXTRA_ARGS=--exact -c 1 --gpus-per-task=1 --gpu-bind=closest" -DCMAKE_BUILD_RPATH="$CRAY_MPICH_DIR/lib;$GTL;$PNETCDF_DIR/lib;$ROCM_PATH/lib" "$@"
nice ninja -C "$B" -k 0 -j "${NPROC:-16}"
