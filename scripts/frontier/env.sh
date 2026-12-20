# Source before building or running the HIP build of cm1k on Frontier (MI250X).
module load PrgEnv-gnu/8.7.0 gcc-native/14.2 cray-mpich/9.1.0 cray-parallel-netcdf/1.12.3.21 cmake/3.31.11 ninja/1.13.2 rocm/7.1.1 craype-accel-amd-gfx90a
module unload darshan-runtime
export MPICH_GPU_SUPPORT_ENABLED=1
# Cray MPI caches links to GPU buffers of the other ranks on a node. Without this it keeps using them after the buffer was freed, and the
# GPU faults (restart_tests on 4 ranks). Recommended in OLCF's Frontier guide; off by default. See docs/reports/09_frontier.md.
export GTL_ENABLE_HSA_IPC_SIGNAL_CACHE=1
export HSA_ENABLE_IPC_MODE_LEGACY=1
