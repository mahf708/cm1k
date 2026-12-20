# cm1k

CM1 in C++/Kokkos for GPU giga-LES. This is a port of the UCLA version of CM1
([mchinita/cm1-ucla](https://github.com/mchinita/cm1-ucla), Fortran, r21.0 plus
UCLA changes) by Maria Chinita and Naser Mahfouz. The goal is LES of the MAGPIE
campaign (trade-wind cumulus near Barbados, August 2023) on domains above 100 km
at 40 m or finer, on DOE GPUs.

**Status (19 Dec 2026):** the dynamical core is ported and reproduces the
Fortran bit for bit in single precision, on CPU and on A100
([report](docs/reports/01_dynamics_core.md)). So does the Morrison microphysics
([report](docs/reports/02_morrison.md)), the sub-grid turbulence and the surface
layer over water ([report](docs/reports/04_turbulence_surface.md)). `cm1k_run`
runs BOMEX from its own initial state with all of this physics
([driver report](docs/reports/03_driver.md)) and writes CM1's netCDF files in
parallel ([output report](docs/reports/06_io.md)). Radiation is not ported yet.

## Where things are

Start with [docs/LOCATIONS.md](docs/LOCATIONS.md). It lists every work folder
on Perlmutter (oracle builds, reference dumps, logs, the CPU pool), the plan,
and the work log.

| Document | What it is |
|---|---|
| [CONTRIBUTING.md](CONTRIBUTING.md) | How to test (Perlmutter first) and when to open a PR |
| [docs/PLAN.md](docs/PLAN.md) | End-to-end plan (phases, exit criteria) and the decisions made so far |
| [docs/DESIGN.md](docs/DESIGN.md) | Code design and porting conventions |
| [docs/STATE.md](docs/STATE.md) | State and field layout, step order, how to add a component |
| [docs/LOCATIONS.md](docs/LOCATIONS.md) | Paths of builds, dumps, logs and pools on NERSC |
| [docs/worklog/](docs/worklog/) | Dated work log, one file per day |
| [docs/reports/](docs/reports/) | One page per test, in the format of the port brief |

## The oracle

`externals/cm1-ucla` is the Fortran model, pinned as a git submodule. Every
test compares against the commit pinned there; moving the pin is a deliberate,
logged change. The current pin is `78c10fc` (19 Dec 2026).

## Build

```bash
git clone https://github.com/mahf708/cm1k && cd cm1k
git config --global url."https://github.com/".insteadOf git@github.com:  # EKAT's Kokkos uses ssh
git submodule update --init --recursive externals/ekat   # EKAT and its Kokkos
git submodule update --init externals/cm1-ucla           # private: needs access

cmake -S . -B build -DKokkos_ENABLE_SERIAL=ON            # add -DCM1K_DOUBLE_PRECISION=OFF for float
cmake --build build -j
cd build && ctest --output-on-failure
```

EKAT needs MPI at configure time. netCDF output needs PnetCDF
(`libpnetcdf-dev`; on Perlmutter `module load cray-parallel-netcdf`).

## CI

- `ci.yml`: CPU build (Kokkos Serial, GCC) and ctest, double and single precision.
- `gpu.yml`: CUDA build (nvcc_wrapper, `nvidia/cuda:12.6.3` container) and
  ctest on a real GPU through [Modal](https://modal.com), double and single
  precision. The runner builds; `scripts/gpu/modal_ctest.py` uploads the build
  tree to a Modal T4 and runs `scripts/gpu/gpu_check.sh` there (report in the
  job summary). It needs the Actions secrets `MODAL_TOKEN_ID` and
  `MODAL_TOKEN_SECRET` (`modal token new`, or Settings > API tokens on
  modal.com); without them the CUDA build still runs and the GPU step is
  skipped with a notice. To save metered Actions minutes it runs on pushes to
  `main` that touch code or the build, on a PR only while it carries the `gpu`
  label, and by hand (Actions > gpu > Run workflow). `ci.yml` skips docs-only
  changes. Pick another GPU (L4, A10G, A100, H100) with the
  `gpu` input of a manual run. On any machine with a GPU,
  `scripts/gpu/gpu_check.sh build gpu_out` runs the same check.

### Frontier (AMD GPUs)

```bash
scripts/frontier/build.sh sp build-hip          # HIP build; dp for double precision
source scripts/frontier/env.sh                  # modules and MPI settings, before running
srun -N 1 -n 8 -c 7 --gpus-per-task=1 --gpu-bind=closest build-hip/src/cm1k_run $N --out out
```

Tests and speed: [docs/reports/09_frontier.md](docs/reports/09_frontier.md).

### Perlmutter GPU nodes

```bash
source /pscratch/sd/m/mahf708/cm1port/env_gpu.sh   # PrgEnv-gnu, cudatoolkit 13.2, CC as nvcc_wrapper's host compiler
cmake -S . -B build-cuda -DCMAKE_C_COMPILER=cc \
  -DCMAKE_CXX_COMPILER=$PWD/externals/ekat/extern/kokkos/bin/nvcc_wrapper \
  -DMPI_H=$MPICH_DIR/include/mpi.h -DKokkos_ENABLE_SERIAL=ON -DKokkos_ENABLE_CUDA=ON \
  -DKokkos_ARCH_AMPERE80=ON -DKokkos_ARCH_ZEN3=ON -DCM1K_DOUBLE_PRECISION=OFF -DCM1K_GPU_AWARE_MPI=ON
cmake --build build-cuda -j 12
```

`MPI_H` is needed because EKAT cannot find `mpi.h` behind `nvcc_wrapper` there.

### Run a case

```bash
N=/pscratch/sd/m/mahf708/cm1port/runs/stage_dump/dyn_sp_n1/namelist.input   # BOMEX, dynamics only
srun -n 4 --gpus-per-node=4 build-cuda/src/cm1k_run $N --out out --set nx=768 --set ny=768 --steps 100
```

It writes `out/stats.txt` and `out/profiles_*.txt`. With `--set rstfrq=SECONDS` it
also writes restart files, and `--restart-file out/restart_NNNNNNNN.nc` continues
from one with the same bits on any number of ranks. `--dump` adds full states for
comparison with the Fortran, and `--restart DIR N` continues from one. An option that is not ported stops the run
with a message.

### Comparison with the Fortran

```bash
R=/pscratch/sd/m/mahf708/cm1port/runs/stage_dump
srun -n 1 build-cuda/tests/validation/cm1k_validate $R/bomex_sp_n1 stages 1 2 10 100
srun -n 4 --gpus-per-node=4 build-cuda/tests/validation/cm1k_validate $R/dyn_sp_n1 run 1 10 100
```

## Licence

CM1 r21.0 is MIT (UCAR, 2022). Ported files keep the licence notices of their
Fortran sources (`lfoice.F` is LGPL 2.1; the random-number generator in
RRTMG's longwave code is BSD). The licence for this repository's own code is
still to be chosen.
