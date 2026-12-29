# cm1k

CM1 in C++/Kokkos for GPU giga-LES. This is a port of the UCLA version of CM1
([mchinita/cm1-ucla](https://github.com/mchinita/cm1-ucla), Fortran, r21.0 plus
UCLA changes) by Maria Chinita and Naser Mahfouz. The goal is LES of the MAGPIE
campaign (trade-wind cumulus near Barbados, August 2023) on domains above 100 km
at 40 m or finer, on DOE GPUs.

**Status (24 Dec 2026).** cm1k runs the full physics of [the cases below](#cases) and of an ice supercell
from a CM1 namelist, on CPUs, NVIDIA GPUs and AMD GPUs.

| | State | Evidence |
|---|---|---|
| Dynamics, Morrison microphysics or saturation adjustment, TKE turbulence, three surface schemes, RRTMG radiation or DYCOMS's longwave formula, forcing and nudging from files, moving grid, adaptive time step | ported | reports [01](docs/reports/01_dynamics_core.md), [02](docs/reports/02_morrison.md), [04](docs/reports/04_turbulence_surface.md), [07](docs/reports/07_rrtmg.md) |
| Agreement with the Fortran | single precision: the same bits in every model state compared, on CPUs and both kinds of GPU. Double precision: the same on CPUs and both kinds of GPU, if the Fortran sums the dry mass in an order-independent way | report [12](docs/reports/12_audit.md) |
| Full BOMEX (6 h) and RICO (24 h) | pass, against 48 and 16 Fortran runs | report [08](docs/reports/08_bomex_rico.md) |
| CM1's netCDF output; restart on any number of ranks with the same bits | done; also in several files and in the background; a few output variables are missing | reports [06](docs/reports/06_io.md), [05](docs/reports/05_restart.md) |
| 200 km x 200 km grids at 40 m and 20 m | run at full size on up to 4096 Frontier GPUs (512 nodes), with RICO-like forcing | report [10](docs/reports/10_scaling.md) |
| Cost of one simulated day on Frontier | about 190 node-hours at 40 m, 1,500 at 20 m with 164 levels, 3,600 to 3,900 at 20 m with 400 levels, 60,000 at 10 m with 800 (extrapolated) | report [10](docs/reports/10_scaling.md) |

What each part computes, equation by equation with the function that does it, and every accepted option: the
[technical report](docs/techreport/cm1k_techreport.pdf).

## Cases

| Case | `testcase` | Namelist | Report |
|---|---|---|---|
| BOMEX, shallow cumulus | 3 | cm1-ucla `les_ShallowCu` | [08](docs/reports/08_bomex_rico.md) |
| RICO, precipitating shallow cumulus | 7 | cm1-ucla `les_ShallowCuPrecip` | [08](docs/reports/08_bomex_rico.md) |
| DYCOMS-II RF01, stratocumulus without drizzle | 4 | cm1-ucla `les_StratoCuNoPrecip` | [19](docs/reports/19_dycoms.md) |
| DYCOMS-II RF02, stratocumulus with drizzle | 5 | cm1-ucla `les_StratoCuDrizzle` | [19](docs/reports/19_dycoms.md) |
| SS11, stratocumulus to cumulus over 72 h | 16 | cm1-ucla `les_SCT_SS11` | [14](docs/reports/14_ss11.md) |
| MAGPIE composite, forcing from files that vary in time | 17 | unpublished, not in this repository: [MAGPIE.md](docs/MAGPIE.md) | [17](docs/reports/17_magpie.md) |
| LBA, shallow to deep convection over land | 20 | cm1-ucla `les_LBA`, `scripts/deepening/make_lba.sh` | [20](docs/reports/20_lba.md) |
| No forcing of its own: a sounding file, and forcing from files if wanted | 0 | your own; [MAGPIE.md](docs/MAGPIE.md) has the file formats | |
| Subsiding shells of Mulhern et al. (2026) | 0 | `scripts/shells/` | [22](docs/reports/22_subsiding_shells.md) |
| MAGIC Leg 15A, and other cases of E3SM's library (IOP files) | 17, with the files of the case | `scripts/magic/make_case.sh`; `scripts/iop/iop2cm1k.py`, [IOP.md](docs/IOP.md) | [25](docs/reports/25_magic.md) |
| EUREC4A flowers of 2 February 2020 (Raghunathan et al. 2025), 83 h | 0 | `scripts/flowers/make_case.py`, with the forcing file of their archive | [23](docs/reports/23_flowers.md) |
| GATE giga-LES (Khairoutdinov et al. 2009); radiative-convective equilibrium (RCEMIP) | 0 | `scripts/gate_rce/make_case.py gate` or `rce` | [18](docs/reports/18_gate_rce.md) |
| ASTEX (GASS/EUCLIPSE), drizzling stratocumulus to cumulus over 40 h | 17, with the files of the case | `scripts/astex/make_case.py` | [21](docs/reports/21_astex.md) |

MAGPIE has the Fortran's bits on a CPU, and the same checksums on Frontier's GPUs and CPUs; a 51 km pilot at 20 m ran for twelve model hours.

**Not there yet:** the MAGPIE case on a 200 km domain, and a rehearsal of an
interrupted run at full size. What is open is in the
[issues](https://github.com/mahf708/cm1k/issues).

**Sunlight under a low model top:** stock CM1 loses 7.2% of the sunlight if the model top is below
about 12 km (report [07](docs/reports/07_rrtmg.md)). cm1-ucla corrects it since `e640474`
(`rad_full_sun = 1`, the default), and so does cm1k; `rad_full_sun = 0` gives stock CM1.

## Where things are

Start with [docs/LOCATIONS.md](docs/LOCATIONS.md). It lists every work folder
on Perlmutter and Frontier (Fortran builds, reference dumps, logs, the CPU pool).

| Document | What it is |
|---|---|
| [CONTRIBUTING.md](CONTRIBUTING.md) | How to test (Perlmutter first) and when to open a PR |
| [docs/PLAN.md](docs/PLAN.md) | End-to-end plan (phases, exit criteria) and the decisions made so far |
| [docs/DESIGN.md](docs/DESIGN.md) | Code design and porting conventions |
| [docs/techreport/](docs/techreport/README.md) | Technical report: the equations as the code solves them, each with its file and function; all options |
| [docs/STATE.md](docs/STATE.md) | State and field layout, step order, how to add a component, options that CM1 does not have |
| [docs/IOP.md](docs/IOP.md) | Cases of E3SM's single-column library: converter from IOP files |
| [docs/MAGPIE.md](docs/MAGPIE.md) | The MAGPIE composite, and the formats of the forcing, nudging, SST and flux files |
| [docs/LOCATIONS.md](docs/LOCATIONS.md) | Paths of builds, dumps, logs and pools on NERSC |
| [docs/gallery/](docs/gallery/README.md) | Pictures and films of the runs |
| [docs/paper/](docs/paper/README.md) | Draft of a paper about the port |
| [docs/worklog/](docs/worklog/) | Dated work log, one file per day |
| [docs/reports/](docs/reports/README.md) | One page per test, with an index |
| [oracle/README.md](oracle/README.md) | The Fortran reference: builds, dumps, ensembles, comparison scripts |

## The oracle

`externals/cm1-ucla` is the Fortran model, pinned as a git submodule. Every
test compares against the commit pinned there; moving the pin is a deliberate,
logged change. The current pin is `88627d6` (29 Dec 2026: radiative heating and cloud paths per mass of dry air, and a first adaptive step that does not see `viscosity`).
References from older pins still match: `cm1k_validate` reads the code version and sets the switches
that give the older behaviour ([oracle/README.md](oracle/README.md)).

## Build

```bash
git clone https://github.com/mahf708/cm1k && cd cm1k
git config --global url."https://github.com/".insteadOf git@github.com:  # EKAT's Kokkos uses ssh
git submodule update --init --recursive externals/ekat   # EKAT and its Kokkos
git submodule update --init externals/cm1-ucla           # private: needs access

cmake -S . -B build -DKokkos_ENABLE_SERIAL=ON -DCM1K_DOUBLE_PRECISION=OFF   # single precision, as in production
cmake --build build -j
cd build && ctest --output-on-failure
```

Without `-DCM1K_DOUBLE_PRECISION=OFF` the build is in double precision. EKAT needs MPI at
configure time. netCDF output and restart files need PnetCDF (`libpnetcdf-dev`; on
Perlmutter `module load cray-parallel-netcdf`). The build uses it if it finds it;
`-DCM1K_ENABLE_PNETCDF=ON` makes a missing library an error.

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
N=externals/cm1-ucla/cm1r21.0/run/config_files/les_ShallowCu/namelist.input
srun -N 1 -n 8 -c 7 --gpus-per-task=1 --gpu-bind=closest build-hip/src/cm1k_run $N --out out
```

Tests and speed: [docs/reports/09_frontier.md](docs/reports/09_frontier.md).

### Perlmutter GPU nodes

```bash
source /pscratch/sd/m/mahf708/cm1port/env_gpu.sh   # PrgEnv-gnu, cudatoolkit 13.2, GPU-aware MPI
module load cray-parallel-netcdf
cmake -S . -B build-cuda -DCMAKE_C_COMPILER=cc \
  -DCMAKE_CXX_COMPILER=$PWD/externals/ekat/extern/kokkos/bin/nvcc_wrapper \
  -DMPI_H=$MPICH_DIR/include/mpi.h -DKokkos_ENABLE_SERIAL=ON -DKokkos_ENABLE_CUDA=ON \
  -DKokkos_ARCH_AMPERE80=ON -DKokkos_ARCH_ZEN3=ON -DCM1K_DOUBLE_PRECISION=OFF \
  -DCM1K_GPU_AWARE_MPI=ON -DCM1K_ENABLE_PNETCDF=ON
cmake --build build-cuda -j 12
```

`MPI_H` is needed because EKAT cannot find `mpi.h` behind `nvcc_wrapper` there.

## Run a case

`cm1k_run` takes a CM1 namelist. A setting of the physics or numerics that is not ported stops it with a message; output variables that are not ported are listed at the start.

```bash
C=externals/cm1-ucla/cm1r21.0/run/config_files
srun -n 4 --gpus-per-node=4 build-cuda/src/cm1k_run $C/les_ShallowCu/namelist.input --out out      # BOMEX, 6 h
srun -n 4 --gpus-per-node=4 build-cuda/src/cm1k_run $C/les_ShallowCu/namelist.input --out big \
     --set nx=768 --set ny=768 --steps 100                       # larger domain, 100 steps
```

| File in `out/` | When |
|---|---|
| `cm1out_stats.nc` | every `statfrq` seconds: CM1's statistics. `stats.txt` is a short text log |
| `cm1out_diag.nc` | every `diagfrq` seconds: CM1's mean profiles |
| `cm1out_NNNNNN.nc` | every `tapfrq` seconds: 2-d and 3-d fields, chosen by the `output_*` switches |
| `restart_NNNNNNNN.nc` | every `rstfrq` seconds and at the end |

- Change any namelist variable with `--set name=value`.
- Files that a case reads (`input_sounding`, `input_grid_z`, `lsforce_tv.dat`, ...) are looked for beside the namelist, or in the directory of `--input-dir DIR`.
- Continue with `--restart-file out/restart_NNNNNNNN.nc`, on any number of ranks, with the same bits.
- Radiation (`radopt = 2`) reads `RRTMG_LW_DATA` and `RRTMG_SW_DATA` from the working directory or from
  `CM1K_RRTMG_DATA_DIR`. `externals/cm1-ucla/cm1r21.0/run` has them.
- `--background-io` writes snapshots and restarts while the model runs on; `--files N` and `--restart-files N` split them.
- `--set budgets=1` adds water, energy and momentum budgets by process. Settings that CM1 does not have: [STATE.md](docs/STATE.md).
- All options: the top of `src/app/cm1k_run.cpp`. The output in detail: [report 06](docs/reports/06_io.md).

## Compare with the Fortran

```bash
R=/pscratch/sd/m/mahf708/cm1port/runs/stage_dump      # Fortran dumps in single precision
srun -n 1 build-cuda/tests/validation/cm1k_validate $R/bomex_sp_n1 stages 1 2 10 100 --tol 0
srun -n 4 --gpus-per-node=4 build-cuda/tests/validation/cm1k_validate $R/dyn_sp_n1 run 1 10 100 --tol 0
```

`--tol 0` asks for the same bits; the default allows round-off. In double precision, use dumps of a Fortran
build with `oracle/exact_mass.patch`.

## Licence

MIT ([LICENSE](LICENSE)), like CM1. The port follows CM1 r21.0 (MIT, UCAR 2022) and the RRTMG radiation in it (AER), whose terms still
apply to the parts translated from them. The math functions in `src/cm1k/share/cm1k_libm*` come from Arm Optimized Routines
(MIT, Arm Limited). Submodules under `externals/` have their own licences.
