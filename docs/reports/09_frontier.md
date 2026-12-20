# cm1k on Frontier (AMD MI250X)

19 December 2026. Code: cm1k `5acdd72` for the comparison tables and "before"; the tuned version for "now". Oracle: cm1-ucla `78c10fc`, rebuilt and rerun on Frontier.

**Result: cm1k builds with Kokkos' HIP backend without changes to its source, and in single precision it has the
Fortran's bits** for BOMEX, RICO and the ice supercell. After tuning, one GCD (half an MI250X, one GPU to the program) runs the
dynamics at 0.7 of the speed of an A100 (0.6 before), and 64 GCDs keep 97% of the speed of one at fixed work per GCD.

Set `GTL_ENABLE_HSA_IPC_SIGNAL_CACHE=1` in every run (`scripts/frontier/env.sh` does): without it Cray MPI can crash the
GPU. Since PR 18, double precision has the Fortran's bits here too ([below](#double-precision-after-pr-18)).

## Build

`scripts/frontier/build.sh <sp|dp> <build dir>`: ROCm 7.1.1 (`amdclang++`), Kokkos 5.2.2 from EKAT, cray-mpich 9.1.0 with
GPU-aware MPI, PnetCDF 1.12.3.21. `scripts/frontier/env.sh` has the modules and MPI settings. `-ffp-contract=off`
applies to host and device. Oracle: gfortran 14.2, `CM1_ENV=oracle/env_frontier.sh oracle/build.sh`.

## Against the Fortran

Field comparisons that are identical in every bit, of all made. One GCD unless stated. Stages check each part of a step
from the Fortran's own input. Runs start from cm1k's own initial state.

| Case | Check | Single | Double |
|---|---|---|---|
| dyn, dynz | stages, steps 1 2 10 100 | 99/99 each | 86/99, 84/99; all within 2e-10 |
| BOMEX, RICO | stages, steps 1 2 10 100 | 475/475 each | 363/475, 385/475; all within 2e-10 |
| dyn, dynz, BOMEX, RICO | initial state | all (40, 40, 50, 50) | all but 2 in each case; within 2e-10 |
| dyn, dynz | run to 1, 10, 100 | 24/24 each | within 2e-10 |
| BOMEX | run to 1, 10, 100 | 54/54 | within 2e-10 |
| RICO | run to 1, 10, 100 | 54/54 | 5 of 54 above 2e-10, largest 1.4e-8 |
| BOMEX, cloudy | stages, steps 1201 1210 1300 | 351/351 | 226/351, within 2e-10 |
| RICO, cloudy with rain | stages, steps 2881 2890 2980 | 351/351 | 231/351, within 2e-10 |
| Supercell with ice | stages, steps 225 300 600 900 | 348/348 | 165/348, within 2e-10 |
| BOMEX, all physics | run to 1200, 1300; 1 and 4 GCDs | 36/36 both | 2 of 36 above 2e-10 (6e-10) |
| RICO, all physics | run to 2880, 2980; 1 and 4 GCDs | 36/36 both | flows have drifted apart (24 of 36 fail) |

Runs on 1 and 4 GCDs end with equal state checksums, in double precision too.

**Double-precision drift.** RICO in double differs from the Fortran by 7e-15 in the Exner perturbation after one step and
is a different realisation after 4 h. Two sources of round-off are known: the Fortran's dry-mass sum depends on the loop order
(report [04](04_turbulence_surface.md)), and the GPU's `pow` rounds differently (report [01](01_dynamics_core.md)). On an A100 these two explain
all of it: with both removed the bits are equal ([report 12](12_audit.md)). The same holds on MI250X, next section.

## Double precision after PR 18

PR 18 replaced the GPU's `exp`, `log` and `pow` by glibc's algorithms. Job 6206972 (20 December, main at `3d84ff7`, code of `e852344`) compared it on Frontier with a
double-precision Fortran that sums the dry mass exactly (`oracle/exact_mass.patch`). Every comparison asks for equal bits (`--tol 0`), and **all are identical**:

| Case, double precision | Stages | Initial state | Free run from cm1k's own start |
|---|---|---|---|
| dyn, dynz | 99/99 each | 40/40 each | steps 1, 10, 100: 24/24 each |
| BOMEX, RICO | 479/479 each | 50/50 each | steps 1, 10, 100: 57/57 each |
| BOMEX, cloudy | 354/354 | | steps 1200, 1300: 38/38 on 1 and on 4 GCDs |
| RICO, cloudy with rain | 354/354 | | steps 2880, 2980: 38/38 on 1 and on 4 GCDs |
| Supercell with ice | 352/352 | | not run |
| RICO with radiation at sunset | not run | | steps 1, 361, 373, 385: 76/76 on 1 and on 4 GCDs |

RICO after 4 h is the case that had drifted into another realisation above.

The same job repeated the other checks with this code. Single precision against the stock Fortran: cloudy BOMEX 354/354, RICO 354/354, supercell 352/352, dynz 99/99; free runs of BOMEX (1 GCD)
and RICO (4) 38/38 each. All 32 unit-test entries pass three times in each precision. The 12 restarts of BOMEX and RICO, from 4 GCDs to 1, 3 and 8, are identical.

## Restart

Full BOMEX (steps 400 to 800) and RICO (600 to 900), written on 4 GCDs and continued on 1, 3 and 8, in both precisions:
all 12 final files have the checksums of the straight run (87 arrays and the header).

## The GPU fault in Cray MPI, and its cure

With the modules' default settings, `restart_tests` on 4 ranks mostly dies with a GPU memory access fault. Ranks on one node
pass GPU buffers to each other through IPC: the receiver maps the sender's buffer and keeps that mapping in a cache. By
default nobody tells the receiver when the sender frees the buffer, so it can use a dead mapping. The test frees and
allocates halo buffers all the time. `GTL_ENABLE_HSA_IPC_SIGNAL_CACHE=1` (cray-mpich 9.1 with ROCm 6.4 or later) adds that message. OLCF's Frontier
guide recommends it, against a memory leak. Job 6204833, 8 runs per line, `HSA_ENABLE_IPC_MODE_LEGACY=1` (set by the cray-mpich module) unless stated:

| Setting | Runs passed | GPU faults | s/step, 8 GCDs | s/step, 32 GCDs |
|---|---|---|---|---|
| default | 3 of 8 SP, 4 of 8 DP | 5, 3 | 0.628, 0.641 | |
| **`GTL_ENABLE_HSA_IPC_SIGNAL_CACHE=1`** | **8 of 8 SP, 8 of 8 DP** | 0 | 0.637, 0.647 | 0.643 |
| `GTL_DISABLE_HSA_CACHE=1` (no cache at all) | 8 of 8 | 0 | | |
| `MPICH_GPU_IPC_ENABLED=0` | 8 of 8 | 0 | 0.717, 0.717 | 0.681 |
| `HSA_ENABLE_IPC_MODE_LEGACY=0`, also with `GTL_HSA_VSMSG_CUTOFF_SIZE=0` | 0 of 8 | 0; fail otherwise | | |

That both the message and no cache cure it is strong evidence for the cause. The guide describes a leak, not a crash; we have not
asked OLCF. `MPICH_SMP_SINGLE_COPY_MODE=NONE`, `HSA_ENABLE_SDMA=0`, `HIP_LAUNCH_BLOCKING=1` and serialized kernels did not help.
Runs that keep their halo plans did not fail with the default: BOMEX on 4 GCDs for 1300 steps and RICO for 2980.

## Tuning

Kernel times (kokkos-tools, jobs 6204884 and 6204895): the five loops of the acoustic step take about 70% of the kernel time of the dynamics, the vertical solver alone 27 to 30%.
Three changes, all with the same bits:

| Change | Effect on one GCD |
|---|---|
| `box3` tiles 128 x 2 x 1 on HIP (Kokkos: 32 x 2 x 4); of 19 tried, the best for RICO; 128 x 4 x 1 is as good for the dynamics | dynamics and RICO +12% |
| Halo loops keep Kokkos' tiles (`slab3`) | halo loops take half the time they take with the long tiles |
| Vertical solver keeps level k-1 in registers, and `box2` tiles 256 x 1 on HIP | solver 8.5 to 6.9 s of a 29 s run |

On other backends only the solver changes. On an A100 it goes from 2.77 to 2.49 ms, with the same checksums (measured in the A100 speed work).

## Speed

Dynamics with one water species, 75 levels, as in report 01 (`cm1k_validate ... time`). Nothing else ran on the nodes.
"Before" is `5acdd72` with IPC off (job 6204663), "now" is this version (job 6204911, other nodes).

| Precision | Points per GPU | s/step before | now | Point-steps/s now | A100 (report 01) | Ratio |
|---|---|---|---|---|---|---|
| single | 19.7 million | 0.281 | 0.229 | 0.86e8 | 1.19e8 | 0.72 |
| single | 44.2 million | 0.614 | 0.531 | 0.83e8 | 1.20e8 | 0.69 |
| single | 78.6 million | 1.135 | 0.899 | 0.87e8 | | |
| double | 19.7 million | 0.550 | 0.430 | 0.46e8 | 0.68e8 | 0.67 |
| double | 44.2 million | 1.217 | 0.954 | 0.46e8 | | |

A whole MI250X (two GCDs) is about 1.4 A100s in single precision.

Weak scaling, 768 x 768 x 75 per GCD, 50 steps:

| GCDs | Nodes | s/step before | now | Efficiency now |
|---|---|---|---|---|
| 1 | 1 | 0.637 | 0.518 | 100% |
| 2 | 1 | 0.650 | 0.532 | 97% |
| 4 | 1 | 0.717 | 0.533 | 97% |
| 8 | 1 | 0.714 | 0.537 | 96% |
| 16 | 2 | 0.708 | 0.531 | 98% |
| 32 | 4 | 0.685 | 0.534 | 97% |
| 64 | 8 | 0.684 | 0.536 | 97% |

One run per row. Repeated runs of one case differ by up to 5%. All checksums are the same before and after.

All physics of RICO (Morrison, turbulence, surface), 512 x 512 x 100 per GCD, first 50 steps from the start, so without clouds:

| GCDs | Nodes | s/step before | now | Point-steps/s per GCD now |
|---|---|---|---|---|
| 1 | 1 | 0.796 | 0.681 | 3.8e7 |
| 8 | 1 | 1.047 | 0.694 | 3.8e7 |
| 64 | 8 | 0.938 | 0.695 | 3.8e7 |

The largest run had 2.8e9 points. The full case has about 1e10.

## Tests of the tuned version

Job 6204909, with the signal cache on: all 18 ctest entries three times in each precision; BOMEX, RICO, supercell and dynz stages in single
precision 351/351, 351/351, 348/348, 99/99 identical, in double within 2e-10; BOMEX on 1 GCD and RICO on 4 from cm1k's own initial state
36/36 identical each; the 12 restarts above identical.

## Open

- The vertical solver is still the largest kernel.
- Other subdomain shapes may like other tiles.
- Radiation in full runs, the moving grid and the output speed on Orion came later: [report 10](10_scaling.md). Double precision has not run at full size.

## Where it is

`F = /lustre/orion/cli115/proj-shared/mahf708/cm1k`; logs in `F/logs/<name>.<job>.log`, results in `F/runs`. Scripts in `scripts/frontier`.

| Job | What | Results | Script |
|---|---|---|---|
| 6204496 | First validation, Fortran cases | `val_6204496`, `routine`, `cloudy_ref`; `rc=` in the log is always 0: read PASS or FAIL | `validate_job.sh` |
| 6204663 | Speed before, restarts | `perf_6204663` | `F/tools/job2.sh` |
| 6204774, 6204884, 6204895 | Tiles, kernel times, solver; tests of main at `dcbb821` | `prof_*`, `tri_*` | `F/tools/job3.sh`, `job5.sh`, `job6.sh` |
| 6204833 | IPC settings | `ipc_6204833`; first tests in `flaky` | `ipc_job.sh` |
| 6204909 | Tests of the tuned version | `val_6204909` | `validate_build_job.sh` |
| 6206972 | Double precision after PR 18, 33 minutes on 5 nodes | `F/scale/runs/val_6206972`, log in `F/scale/logs`; Fortran in `F/scale/oracle/build/exact_dp` | `scripts/scaling/val18.sh`, `build_exact.sh` |
| 6204911 | Speed now | `perf_6204911` | `perf_job.sh` |

The `debug` QOS took one submitted job at a time; small jobs with `-q normal` also started within about a minute (evening of 19 Dec).
