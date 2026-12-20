# Source before building or running the HIP build of cm1k on Frontier (MI250X).
module load PrgEnv-gnu/8.7.0 gcc-native/14.2 cray-mpich/9.1.0 cray-parallel-netcdf/1.12.3.21 cmake/3.31.11 ninja/1.13.2 rocm/7.1.1 craype-accel-amd-gfx90a
module unload darshan-runtime
export MPICH_GPU_SUPPORT_ENABLED=1
# Cray MPI's GPU-to-GPU IPC faulted (GPU memory access fault) in restart_tests on 4 ranks, where halo buffers are freed and allocated
# again during the run; without it 16 of 16 runs pass. See docs/reports/09_frontier.md before turning it on.
export MPICH_GPU_IPC_ENABLED=${MPICH_GPU_IPC_ENABLED:-0}
