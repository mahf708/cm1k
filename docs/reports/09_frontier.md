# cm1k on Frontier (AMD MI250X)

19 December 2026. Code: cm1k `5acdd72` (before PR 11 and PR 12). Oracle: cm1-ucla `78c10fc`, rebuilt and rerun on Frontier.

**Result: cm1k builds with Kokkos' HIP backend without changes to its source, and in single precision it has the
Fortran's bits** for BOMEX, RICO and the ice supercell. One GCD (half an MI250X, one GPU to the program) runs the
dynamics at 0.6 of the speed of an A100. With fixed work per GCD, 64 GCDs keep 93% of the speed of one.

Two limits: Cray MPI's GPU-to-GPU IPC must be off for now (below), and long double-precision runs do not stay with the Fortran.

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
(report [04](04_turbulence_surface.md)), and the GPU's `pow` rounds differently (report [01](01_dynamics_core.md)). That these two explain all
of it on Frontier is likely, but was not tested: that needs the oracle with `exact_mass.patch` and a CPU build of cm1k.

## Restart

Full BOMEX (steps 400 to 800) and RICO (600 to 900), written on 4 GCDs and continued on 1, 3 and 8, in both precisions:
all 12 final files have the checksums of the straight run (87 arrays and the header).

## Unit tests, and the fault with GPU IPC

With `MPICH_GPU_IPC_ENABLED=0`, all 16 ctest entries pass, three times in each precision.

With Cray MPI's default (IPC on), `restart_tests` on 4 ranks fails:

| Setting | Ranks passing, 4 runs of 4 ranks | GPU memory access faults |
|---|---|---|
| default | 0 of 16 | 5 |
| `MPICH_GPU_IPC_ENABLED=0` | 12 of 16 (the third run was killed at its 60 s limit), then 16 of 16 | 0 |
| `MPICH_SMP_SINGLE_COPY_MODE=NONE`; `HSA_ENABLE_SDMA=0`; `HIP_LAUNCH_BLOCKING=1`; serialized kernels and copies | 0 of 16 each | 4 to 8 |
| `MPICH_GPU_IPC_CACHE_MAX_SIZE=1` | 0 of 16 (killed at 120 s) | 0 |
| `MPICH_GPU_IPC_THRESHOLD=100000000` | 8 of 16 | 0 |
| All GPUs visible to each rank | 0 of 16 (`hipErrorIllegalAddress`) | 0 |

These ran next to the validation runs, so run times do not count. The fault goes with IPC. The test frees and allocates
halo buffers all the time, so stale IPC handles of freed memory are a likely cause, not a proven one. Runs that keep their
halo plans did not fail with IPC on: BOMEX on 4 GCDs for 1300 steps and RICO for 2980 have the right bits. Until it is
understood, `env.sh` turns IPC off.

## Speed

Dynamics with one water species, 75 levels, as in report 01 (`cm1k_validate ... time`). Nothing else ran on the nodes.

| Precision | Points per GPU | s/step, 1 GCD | Point-steps/s, 1 GCD | A100 (report 01) | Ratio |
|---|---|---|---|---|---|
| single | 19.7 million | 0.281 | 0.70e8 | 1.19e8 | 0.59 |
| single | 44.2 million | 0.614 | 0.72e8 | 1.20e8 | 0.60 |
| single | 78.6 million | 1.135 | 0.69e8 | | |
| double | 19.7 million | 0.550 | 0.36e8 | 0.68e8 | 0.53 |
| double | 44.2 million | 1.217 | 0.36e8 | | |

A whole MI250X (two GCDs) is therefore about 1.2 A100s in single precision. The code was tuned on neither GPU. Why a GCD is slower has
not been measured yet.

Weak scaling, 768 x 768 x 75 per GCD, 50 steps, IPC off:

| GCDs | Nodes | s/step | Efficiency against 1 GCD |
|---|---|---|---|
| 1 | 1 | 0.637 | 100% |
| 2 | 1 | 0.650 | 98% |
| 4 | 1 | 0.717 | 89% |
| 8 | 1 | 0.714 | 89% |
| 16 | 2 | 0.708 | 90% |
| 32 | 4 | 0.685 | 93% |
| 64 | 8 | 0.684 | 93% |

- One run per row. The same 1-GCD case took 0.614 and 0.637 s in two runs (60 and 50 steps), so differences of 4% mean little.
- On one full node, IPC on takes 0.631 and 0.638 s/step, IPC off 0.719 and 0.717: turning it off costs 12% of the speed. Checksums are equal.

All physics of RICO (Morrison, turbulence, surface), 512 x 512 x 100 per GCD, first 50 steps from the start, so without clouds:

| GCDs | Nodes | s/step | Point-steps/s per GCD |
|---|---|---|---|
| 1 | 1 | 0.796 | 3.3e7 |
| 8 | 1 | 1.047 | 2.5e7 |
| 64 | 8 | 0.938 | 2.8e7 |

The largest run had 2.8e9 points. The full case has about 1e10.

## Open

- Where the time goes on a GCD, and whether other loop tile sizes help.
- The cause of the IPC fault; a small reproducer for OLCF.
- Full physics loses more speed than the dynamics from 1 to 8 GCDs (16 to 25%).
- Not run on Frontier: radiation (PR 12), the moving grid, output speed on Orion, more than 8 nodes.

## Where it is

`F = /lustre/orion/cli115/proj-shared/mahf708/cm1k`. Job scripts as run: `scripts/frontier/validate_job.sh` and `perf_job.sh`
(copies of `F/tools/job1.sh`, `job2.sh`). Validation: job 6204496 (4 nodes, 45 min), `F/runs/val_6204496`, log
`F/logs/cm1k-val.6204496.log` (its `rc=` is always 0: read PASS or FAIL). Restart and speed: job 6204663 (8 nodes, 17 min),
`F/runs/perf_6204663`, `F/logs/cm1k-perf.6204663.log`. IPC tests: `F/runs/flaky`. Fortran cases: `F/runs/routine`, `F/runs/cloudy_ref`.
About 5.2 node-hours of cli115, debug queue.
