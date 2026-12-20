# Faster full-physics runs on A100

**Result.** cm1k with all physics takes 1.3 to 1.7 times less time per step on
Perlmutter's A100s, and every bit of the results is the same as before. The 200 km
giga-LES grid at 40 m (5000 x 5000 x 164 points, all physics and radiation) went from 1.42
to 0.84 s per step on 64 A100s.

## Before and after

Single precision, 80 GB A100s, measured on 19 Dec 2026. "Before" is main at dcbb821.

| Case | Points per GPU | GPUs | Before (s per step) | After | Ratio |
|---|---|---|---|---|---|
| Giga-LES, 40 m, 24.3 m levels, RRTMG every 60 s | 64 million | 1 | 1.277 | 0.828 | 1.54 |
| The same, 1250 x 1250 | 64 million | 4 | 1.427 | 0.851 | 1.68 |
| The same, 5000 x 5000 (200 km) | 64 million | 64 | 1.424 | 0.843 | 1.69 |
| 20 m grid, 10 m levels, clear sky, no radiation, 384 x 320 x 400 | 49 million | 1 | 0.673 | 0.429 | 1.57 |
| RICO after 4 h, cloudy, 30 acoustic steps, no radiation, 512 x 384 x 100 | 20 million | 1 | 0.376 | 0.290 | 1.30 |

- The giga-LES case is RICO-like forcing with dt 2 s, the RRTMG radiation, SS11 surface fluxes, a
  moving grid, Morrison and TKE turbulence. It is clear for the 60 steps timed. One step in 30 calls the radiation.
- The 5000 x 5000 run has the same checksums as the run on Frontier (report 10): step 30 `acbc5472d564d7b6`, step 60 `88067d4657962b0e`.
- 64 A100s take the same time per step as 4, so this case loses nothing between 4 and 64.
- One call of the radiation for 390,625 columns went from 5.78 to 2.74 s. At one call per minute it is
  now 11% of the run. Calling it less often is a choice about the physics; nothing was changed there.

## What was slow

Kernel times came from a small Kokkos tool that waits for each kernel (`S/ktimer`). `ncu` could not run,
because NERSC's monitoring holds the counters; `nsys` was not needed. In the 20 m case, before:

| Part | ms per step |
|---|---|
| Acoustic steps | 245 |
| Advection of 10 scalars | 206 |
| Microphysics, with no cloud anywhere | 65 |
| Turbulence | 52 |
| Momentum advection | 50 |
| Halo exchange (1 GPU) | 16 |

Nearly every kernel was limited by memory traffic, about 1.0 to 1.4 TB/s, not by arithmetic.
So the work was to read and write less.

## What changed

| Part | Change | Effect |
|---|---|---|
| Acoustic steps | The matrix of the vertical solver is factored once per Runge-Kutta stage, not in every acoustic step. Seven kernels became three: `sound_uv`, `sound_up`, `sound_down`. The first step reads the old state directly instead of copying it | 245 to 197 ms |
| Advection | Mass fluxes are computed where they are used, not stored. A kernel reads each stencil value once. The limiter for negative values runs only on points next to a negative value | scalars 206 to 109 ms, momentum 50 to 31 ms |
| Microphysics | A small kernel first settles the clear columns; the large kernel gets a list of the rest. The large kernel uses 64 threads per block | clear sky 65 to 4.3 ms; cloudy 49 to 47 ms |
| Radiation | Four spectral points go through the column together, so flux sums are read and written a quarter as often. Gas optics and transfer are separate kernels. The shortwave stores less | 5.78 to 2.74 s per call |
| Loop shape on CUDA | `box3` tiles 64 x 4 x 1, `box2` 64 x 2 | part of the above |

The order of every sum and product is the Fortran's, so no bit changes and no statistical test was needed.

## What did not help

- Fusing advection kernels into large ones: slower (0.78 s per step), because the kernels ran out of registers.
- Passes of 2 or 8 spectral points instead of 4, forced unrolling, or smaller thread blocks in the radiation: within 3%.
- Larger radiation blocks (more than 4 GiB of work arrays): 12% faster at 8 GiB. The default stays at 4 GiB to leave room for the grid.
  `CM1K_RRTMG_SCRATCH_GIB` changes it.

## Memory

Peak device memory of the giga-LES case on one GPU, from `nvidia-smi`:

| Columns | Points | Peak |
|---|---|---|
| 625 x 625, before | 64 million | 29.1 GiB |
| 625 x 625, after | 64 million | 28.9 GiB |
| 1100 x 1100, after | 198 million | 76.2 GiB of 80; fits |
| 1150 x 1150 | 217 million | does not fit |
| 750 x 750, 40 GB A100 | 92 million | 38.9 GiB of 40; fits |
| 775 x 775, 40 GB A100 | 98 million | fits, but the radiation has less room and takes 1.4 times as long per column |

800 x 800 starts on a 40 GB A100, but the radiation is then about twelve times slower per column. These are one-GPU runs; with several GPUs the halo buffers need a little more.

## Checks

| Check | CPU | A100 |
|---|---|---|
| Parts of a step from the Fortran's own input (`cm1k_validate stages`), 15 cases each in single and double precision: BOMEX, RICO, moving grid, other surface schemes, supercells with ice and with hail, radiation | single: same bits in all; double: same bits, except round-off in pressure and density in 5 cases, which vanishes with the exact dry-mass sum in the Fortran (report 12) | single: same bits in all; double: round-off, within the tolerance of 2e-10 (4 eps for pressure) |
| Radiation routine dumps (`rrtmg_check`), 5 cases, and microphysics dumps (`morrison_check`), 4 cases | same bits, single and double | single: same bits; double: round-off (radiation 2e-11 of the maximum, microphysics 1e-12 of its change) |
| Unit tests on 1 and 4 ranks (3 was skipped by a mistake in the test script, [report 12](12_audit.md)) | pass, single and double | pass, single and double |
| BOMEX (800 steps), RICO (900) and RICO on a moving grid (900), restarted on other rank counts | same bits on 64, 48 and 16 ranks, single and double; the state is also the one from before this work | same bits on 4, 1, 3 and 8 A100s; same state as before this work, in single and in double precision; in single also the bits of the CPU |

## PR 17 on A100

PR 17 changed how the large microphysics kernel gets its data, for AMD's compiler ([report 10](10_scaling.md), which also has the speed on MI250X).
On an A100 it changes nothing. Cloudy RICO case of the first table, single precision, one 80 GB A100, three alternating runs of each version:

| Version | `morrison_driver`, ms per block (timer) | s per step, 60 steps |
|---|---|---|
| e0cc786, without PR 17 | 15.70, 15.80, 15.66 | 0.304, 0.289, 0.289 |
| 7681777, with PR 17 | 15.73, 15.73, 15.70 | 0.304, 0.289, 0.289 |

All six runs end with the checksum `8db85b747fd5453e`. With PR 17, the microphysics dumps (4 cases, 13 steps) and the parts of a step in
RICO, the supercell and the supercell with hail have the Fortran's bits. So both kinds of GPU use the same code.

## Cost on CPU

The CPU build got slower: on 64 ranks RICO takes 0.167 s per step instead of 0.130 in single precision and 0.186 instead of 0.163 in double,
BOMEX 0.031 instead of 0.026 in single (measured again on 20 Dec, same checksums). The first version of this report guessed that the column loops of the solver no longer
vectorise. The kernel timer shows otherwise: the acoustic steps cost the same as before (4.5 against 4.7 s per 100 steps). The extra time is in the
advection kernels, which now compute fluxes and tendencies of a point in one pass, good for a GPU and bad for a CPU's
vector units. Rewriting their inner loop did not make GCC vectorise it. CPU runs are only used for checks, so this stays.

## Open

- The halo exchange takes 15 to 22 ms more per step on 4 or 64 GPUs than on one. Computing while messages travel could win back part of it.
- The acoustic steps are now 45% of the step in the 20 m case and 48% in the RICO case, and close to the memory speed.

## Where it is

`S = /pscratch/sd/m/mahf708/cm1port/speed`: `bin/` (binaries), `bench.sh`, `giga.sh`, `radt.sh` (timing), `ktimer/`
(kernel timer), `val/` (tested binaries), `runs/` (logs), `review/` (codex and agy).
Jobs: 63518422, 63518423, 63520084 (giga-LES), 63520083 (A100 checks), 63520456 (memory, 40 GB), interactive 63516377, 63518474, 63541351 (PR 17).
