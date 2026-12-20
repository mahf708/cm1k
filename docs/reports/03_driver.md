# Initial state, driver, many ranks and many GPUs

19 December 2026. Oracle: cm1-ucla `78c10fc`.

**Result: `cm1k_run` takes a CM1 namelist and runs the dynamics of BOMEX from
its own initial state to the end.** In single precision the initial state, every
later step and the halos carry the same bits as the Fortran on CPU (1 and 16
ranks) and A100. Runs on 1 to 32 A100s end with equal checksums. Double
precision is bit-identical within a step on the CPU and agrees to round-off
elsewhere.

"Dry" means that no physics process runs. Water vapour is carried, the
large-scale forcing acts, and there is no surface flux, turbulence, cloud or
radiation. Full BOMEX needs the turbulence and surface components; they plug in
as a `Process` and the driver does not change.

## What was added

- **Initial state** (`src/cm1k/init`): grid (uniform and stretched), BOMEX and
  RICO soundings and winds, base state, damping layer, large-scale forcing, and
  the random perturbations. gfortran's random-number generator is reproduced
  bit for bit. Each rank jumps to its own part of the sequence, so it does not
  draw the numbers of the whole domain. Options that are not ported throw.
- **Driver** (`src/app/cm1k_run.cpp`): time loop, domain statistics, mean
  profiles, dumps and restart. It stops at a Courant number of 1.5, like CM1,
  or if a field becomes NaN.
- **Arrays above 2^31 elements** on the GPU (below).

## Checks against the Fortran

Both precisions unless stated. "Identical" means zero differing points.

| Check | Ranks | Single | Double |
|---|---|---|---|
| Initial state: dyn, dynz (stretched grid), bomex, rico; columns and fields | 1 CPU | identical | identical |
| Initial state: dyn, bomex, rico | 16 CPU | identical | identical |
| Initial state: dyn, dynz, bomex | 1 A100 | identical | two columns or fields per case at round-off |
| Halos after an exchange, steps 0, 1, 10, 100: dyn, bomex, rico | 16 CPU | identical | identical |
| Each part of steps 1, 2, 10, 100: dyn | 16 CPU | identical | identical |
| 100 steps from cm1k's own initial state: dyn | 16 CPU | identical | below 2e-10 |
| 100 steps from cm1k's own initial state: dyn | 1 A100 | identical | below 2e-10 |
| Each part of a step, cloudy BOMEX and RICO with Morrison | 1 CPU | identical (165 of 165) | identical (165 of 165) |
| The same | 1 A100 | identical (165 of 165) | below 2e-10 relative (138 of 165 identical) |
| Restart at step 50 against a straight run to 100 | 16 CPU, 4 A100 | same bits | same bits |
| Unit tests | 1, 3, 4 CPU; 1, 4 A100 | pass | pass |

The planning thread ran the validator of PR 4 on the four cloudy cases
independently: 123 of 123 comparisons identical on each.

The driver's statistics equal the Fortran's `cm1out_stats.nc` at all six output
times. Mean profiles and variances agree with `cm1out_diag.nc` to 6e-8
relative, the rounding of that file.

## Speed on many GPUs

Dynamics with one water species, single precision, 75 levels, 50 steps,
A100 SXM4 40 GB, GPU-aware MPI. Every run of one size ends with the same
checksum.

| GPUs | Strong: 1536 x 1536 | Efficiency | Weak: 768 x 768 per GPU | Efficiency |
|---|---|---|---|---|
| 4 (one node) | 0.373 s/step | 100% | 0.373 s/step | 100% |
| 8 | 0.189 | 99% | 0.372 | 100% |
| 16 | 0.099 | 95% | 0.373 | 100% |
| 32 | 0.055 | 84% | 0.374 | 99.6% |

- All rows come from one 8-node allocation. Its eight nodes, timed one by one on
  the 4-GPU case, agree to 0.4%.
- Other Perlmutter nodes are 12% faster: 0.331 s/step for the same 4-GPU case on
  nid200401, with the old and the new code equally fast on one node. Compare
  timings only within one set of nodes.
- Cray MPI prints that GPU IPC is disabled, because it starts before Kokkos has
  picked its GPU. Giving each rank one visible GPU removes the message and
  changes nothing (0.372 against 0.373 s/step; 0.0214 in both at 256 x 256).
- With Morrison and its ten species switched on (no cloud forms), 768 x 768 x 75
  on 4 GPUs takes 0.154 s/step, 2.9e8 point-steps/s.
- The largest run was 1.4e9 points. The 200 km domain at 20 m has 1e8 columns,
  so about 1e10 points and several hundred GPUs: not tested.

## Arrays above 2^31 elements

Kokkos gives a device View the index type of the memory space, which is 32 bits
for CUDA. An isolated test of a species array with 2.2e9 elements stops on an
A100 with `cudaErrorIllegalAddress`; so does 4.4e9. This confirms the cause of
the crash seen with Morrison's work array.

`FArray<4>` now computes its own offset, 64 bits between species and 32 bits
within one. Species are taken with `slice()`, not `Kokkos::subview`. The same
test passes at 2.2e9 (both precisions) and 4.4e9 elements (single), including
fill and copy. An array of lower rank above 2^31 points throws, as it would not
fit any current GPU next to the other fields. Speed is unchanged (0.372 and
0.372 s/step with one species, 0.156 and 0.154 with ten).

With ten species the limit is at 2.1e8 points per GPU. At about 77 arrays, a
40 GB A100 is full at 1.3e8, so this matters for larger GPUs, or more species.

## Restart and output: what is missing

The restart points below are solved by the restart files of
[05_restart.md](05_restart.md).

- A dump holds the state of the dynamics, Morrison's tendencies and TKE, but not
  a process's own fields (accumulated rain, surface and radiation fields).
  Components with memory must add theirs.
- A dump of several ranks restarts only on the same decomposition; others throw.
- A dump is one file per field and rank. That is fine for tests and wrong for
  thousands of GPUs. Production needs parallel I/O.
- Initial state: `testcase` 3 and 7 only (the BOMEX and RICO settings). MAGPIE
  needs its own sounding.

## Review

codex and agy read the code. Fixed from it: multi-rank dumps were accepted on
another decomposition, stability was checked only at statistics times, write
errors were ignored, an interrupted dump could look complete, and profiles used
one reduction per quantity. agy's claim that nvcc rejects the nested lambdas did
not hold: the CUDA build compiles and passes.

## Where the files are

`W = /pscratch/sd/m/mahf708/cm1port`. CPU: `W/dyncore/validate/init4`, task
`70-dyncore-init4.sh` of the CPU pool (`task.sh` there is a copy). GPU:
`W/dyncore/gpu/init3`, GPU pool task `84-cm1k-init-c.sh`; speed before and after
in `W/dyncore/gpu/ab` (tasks 85, 86); scaling in `W/dyncore/gpu/scale2` (task
`87-cm1k-scale-8n-b.sh`, job 63477751; an earlier set on mixed nodes in
`W/dyncore/gpu/init1`, tasks 80 and 81); GPU binding in `W/dyncore/gpu/bind`
(task 88); the crash in task `83-cm1k-big-a.sh`. 16-rank dumps:
`W/runs/stage_dump/dyn_{sp,dp}_n16`, `W/runs/{bomex,rico}_dump/ref_{sp,dp}_n16`.
Reviews: `W/dyncore/review/{codex,agy}_init.txt`.
