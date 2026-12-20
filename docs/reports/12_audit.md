# 12. Audit of the repository (20 Dec 2026)

Naser asked for an audit of the whole repository: pages out of date, drifts without an explanation, open points that nobody
closed. All pages were read against the code at `7ef1a65` (the fixes are PR 18), codex and agy did the same independently, and what could be
settled by a test was tested. This page has the results, what each reviewer found, and what stays open.

**In short**

- The double-precision drift is explained and gone. In every case compared, cm1k has the Fortran's bits in double precision too, on CPU and on an
  A100, if the Fortran adds up the dry mass in an order-independent way. The same holds on AMD GPUs (tested after the audit).
- PR 16 made CPU runs 14 to 28% slower because of the fused advection kernels, not because of the solver as guessed before. It stays.
- Some settings were accepted and did nothing, and some checks could pass without checking. These are fixed, with tests.
- One published number was wrong: 4 of 16 double-precision RICO members pass the 3 sigma rule, not 5. The verdict does not change.
- One decision is needed before production: `rad_full_sun` ([issue 19](https://github.com/mahf708/cm1k/issues/19)).

## Double precision: same bits

Reports 01, 03, 04, 07, 08 and 09 noted differences in double precision without one explanation. There are two causes:

1. **The Fortran's dry-mass sum.** `apmasscon = 1` corrects the pressure with a global sum, whose last bits depend on the order and so on
   the number of ranks. Two Fortran runs on different ranks drift apart in the same way. cm1k sums exactly. With
   `oracle/exact_mass.patch` the Fortran does too.
2. **`exp`, `log` and `pow` on the GPU.** NVIDIA's functions round differently from glibc's in the last bit. cm1k now computes glibc's algorithms
   itself in double precision (`share/cm1k_libm.hpp`), as it already did in single precision.

All comparisons below ask for equal bits (`--tol 0`). The Fortran has the exact sum in double precision and is the stock code in single precision.

| Case | What is compared | CPU | A100 |
|---|---|---|---|
| BOMEX, double | parts of steps 1, 2, 10, 100 | 479 of 479 identical | 479 of 479 |
| RICO, double | the same | 479 of 479 | 479 of 479 |
| Dry bubble; the same on a stretched grid, double | the same | 99 of 99 each | 99 of 99 each |
| These four, double | own initial state, then free run to step 100 | not repeated | 50, 50, 40, 40 fields of the initial state and 76, 76, 32, 32 of the run: all |
| BOMEX with `cecd = 3`, double | parts of steps 1, 100, 1201, 1300 | 438 of 438 | 438 of 438 |
| RICO at sunset with radiation, double | one free run from step 0, compared at 1, 361, 373 and 385 | 76 of 76 | 76 of 76 |
| RICO with radiation, adaptive step, double | free run to step 600 | [report 08](08_bomex_rico.md) | 114 of 114 (before this work only 45 of the 90 fields to step 300 were identical) |
| RICO, moving grid, radiation, Seifert-Beheng rain (`irain = 1`), `sfcmodel = 3`, adaptive step, double | own initial state, free run to step 220 (30 min) | 120 of 120, and all snapshots and statistics | not run |
| The same with the default rain (`irain = 0`); without the moving grid; with `sfcmodel = 1` | own initial state, free run to step 90 | 120, 114, 120: all | only as 30 minutes of output, next table |
| BOMEX, RICO, supercell with graupel, with hail, RICO with radiation, moving grid at 50 and 100% of the wind, single | parts of steps | all (320, 320, 352, 352, 472, 574, 574) | all; the graupel supercell was not run |

The C++ versions of `exp`, `log` and `pow`, compiled for a CPU, were compared with glibc 2.38 on 1.3e10 random inputs each: none differs. The unit test does the same on the
GPU with 200,000 inputs. Below -512 glibc's `exp` takes a path of its own, which the first version missed. The unit test found it (5 inputs), and 2e7 inputs beyond
512 now agree on the CPU (`logs/libm_exp_range.txt`).
Speed in double precision on an A100, RICO with radiation, steps 100 to 300: 0.127 s per step, 0.126 before (one run each).

The validator cannot compare the parts of a step with radiation in double precision on several ranks, or without dumps of the radiation routines, which the exact-sum runs lack.
Those runs were refused; the free runs above take their place.

Repeated on Frontier's MI250X after the audit, with its own Fortran runs: all comparisons identical, also RICO free runs to step 2980 (4 h) ([report 09](09_frontier.md#double-precision-after-pr-18)).

**A wrong turn.** A 30-minute double-precision run with radiation and a moving grid first differed from the Fortran after 15 minutes. The Fortran was an early
test build (`build/exact_dp`), which also rounds the domain means. Against the right build (`sgs/oracle_exact`) every snapshot and statistic is identical.

## CPU runs got slower in PR 16

RICO on 64 ranks takes 0.167 s per step instead of 0.130 (single) and 0.186 instead of 0.163 (double); BOMEX 0.031 instead of 0.026. A kernel
timer shows the same time in the acoustic solver and more in the advection, which now computes the fluxes and the tendency of a point in
one pass. GCC does not vectorise that. Details in [report 11](11_a100_speed.md). CPU runs only serve as checks, so the GPU version was kept.

## Errors in the code, fixed

| What was wrong | Effect | Found by |
|---|---|---|
| `rad_full_sun` could not be switched on from `cm1k_run` or a namelist | the documented correction stopped with an error | agy, codex |
| `imove` other than 0 and 1, `iprcl`, `iconly`, and without the sub-grid scheme `bbc` and `tbc` were accepted without an effect | another experiment than asked for; they stop now | agy, codex |
| `--set` refused variables that the namelist file leaves at their default, and took `5oops` as 5 | | codex |
| The radiation interval, if a step was ever longer than `dtrad`, and the length of the last step were not in restart files | a restarted adaptive run could call the radiation at other times | agy, codex |
| The restart file did not hold `viscosity`, `pr_num`, `output_rain` to compare | a restart with other values was not noticed | codex |
| Unit tests for "1, 3 and 4 ranks" ran on 1 and 4: the third number is a step | they run on 1 to 4 now | agy |
| `cm1k_validate` could pass without comparing anything; on several ranks a rain difference on another rank was lost | it fails now, and lists the fields that the dumps lack | codex |
| The build without MPI was broken again | | agy, codex |
| Snapshots used the file system's default stripes, `--io-hint` did not reach them, and restart files stopped at 64 stripes | slow files; now one rule for both, up to 128 stripes | agy |
| The limiter allocated GPU memory for every species in every step | | agy |
| Ranks could open files before rank 0 had made the directory | | agy |
| The second rain total (`rain2`), the radiation fluxes and heating rates were missing from the output | ported, without clear-sky heating and cloud fraction | this audit |

`cm1k_run --checksum` now also prints, at the end and if built with PnetCDF, a checksum of the model state in a restart file: fields, clocks, surface and radiation, not the options.
The checksum on every line of statistics covers the dynamics only, as before.

**The new output against the Fortran.** RICO with a moving grid and radiation, 30 minutes, 16 ranks against 64 of the Fortran:

| File | Single precision | Double precision |
|---|---|---|
| Snapshots at 0, 15 and 30 min (89 shared variables) | 83, 82, 82 identical, the others below 1e-5 | all 89 identical in each |
| Statistics (111 shared, 31 times) | 107 identical, the others below 1e-5 | all identical |
| Profiles (388 shared, 7 times) | 330 identical; 8 above 1e-5 | 361 identical; 15 above 1e-5 |

An A100 gives the same counts (one more identical profile in single precision). This comparison found one more place: the statistics and profiles still used
NVIDIA's `pow`, which made the pressure perturbation of the start 1e-11 Pa instead of 0. They use glibc's algorithm now too.

The profiles above 1e-5 are the resolved TKE (CM1 and cm1k define it differently, [report 08](08_bomex_rico.md)), third moments, and second moments of
the start, which are 1e-26 instead of zero.

## Errors in the analysis scripts, fixed

| Script | What was wrong |
|---|---|
| `oracle/three_sigma.py` | a level where no Fortran member has cloud passed whatever cm1k had there, and missing values passed. The only verdict that changes: RICO double, 4 of 16 (was 5), Fisher test p = 0.65 |
| `oracle/compare_runs.py` | skipped values above 9e5 and missing values. Repeated: the largest difference of the 20 paired runs stays 5.5e-5, apart from the height of the strongest mean wind, which jumps between levels (report 08) |
| `scripts/scaling/cmp_dt.py` | could not produce the table in [report 10](10_scaling.md) that cites it. Rewritten |
| `oracle/cmpnc.py`, `oracle/three_sigma.py`, `scripts/scaling/{common,s4,val16}.sh` | did not report failures in their exit status |

## Tests of these changes

| Check | Result |
|---|---|
| Unit tests on CPU, 1 to 4 ranks, single and double (10 programs) | 80 of 80 runs pass (`big_array_tests` only runs when asked for) |
| Unit tests on an A100, single and double | 80 of 80 runs pass |
| Speed, giga-LES case on one A100 (625 x 625 x 164, single) | 0.826 and 0.826 s per step; 0.833 and 0.825 before. Same checksums |
| Build without MPI | compiles; not run |

## What the reviewers contributed

codex and agy each read the whole repository, then the changes. Their texts are in `W/audit/review/`
(copy: `/global/cfs/cdirs/m5451/mahf708/cm1port/logs/audit_review/`).

**codex** was strongest on evidence. It recomputed the ensemble statistics and found the wrong RICO member; it found that the scaling runs had the
sun of the stock namelist and not that of Barbados; and it counted the random seeds of the radiation: in single precision there are only 9,088
different ones for 16,384 columns. Ideas we should take up:

- A water and energy ledger for every process, to know how well the model conserves what it rains. Done ([report 06](06_io.md), "Budgets").
- Put errors into the code on purpose and see whether the tests find them. Done (below).
- Run one case with several grid velocities. The clouds should not notice.
- Compare cloud sizes, cold pools and spectra, not only profiles.
- Rehearse an interrupted full-size run with a restart on another number of GPUs. Done at small size ([report 05](05_restart.md)).

**agy** was strongest on the code: the limiter's allocations, the rank counts of the tests, the missing restart state, the stripes. Ideas:

- One halo message for all moisture species instead of ten, and no waiting for the GPU between them.
- Write files in the background while the model runs on. Done ([report 05](05_restart.md)).
- One kernel for all levels of the profiles instead of several per level.
- Radiation on coarser or alternating columns: at 20 m its one-dimensional columns are not physical anyway.
- One small test with all production settings together. Done: `rrtmg_tests.cpp`, with a restart.

Both found two errors in the first version of these changes (the radiation interval when the first step is longer than `dtrad`, and the range of
`exp`). A third reading, of this page, corrected it in a dozen places: codex noticed that the runs called "Seifert-Beheng" had the default rain scheme,
and a run with the right one was added; agy found claims wider than their tests. Claims that did not hold: a division by zero in the Morrison scheme cannot happen (agy showed this itself), and the 23% lost on 512 Frontier nodes is not
explained by the allocations, which are the same on any number of nodes; it was not measured.

Both also read the code for issues 20 to 35. Each found errors in the background writing that the tests had not shown ([report 05](05_restart.md), "Review"). agy found that the energy budget
left out the vertical velocity, and that `t33` ignored `fix_wdiff`; codex found that a failed rename on rank 0 was not told to the other ranks.

## Tests of the tests (issue 35)

Sixteen errors were put into the source on purpose, one at a time (single precision, CPU). Each variant went through the unit tests on 1 to 4
ranks and through `cm1k_validate --tol 0` against the Fortran: single steps and runs of RICO and of the supercell.

| Error | Unit tests before | Fixed sums (new) | Against the Fortran |
|---|---|---|---|
| none | pass | pass | pass |
| halo of theta missing in the lowest level | found | found | found |
| halo of the eddy viscosity missing in one level | found | found | found |
| divergence damping missing | **missed** | found | found |
| dry-mass correction with the wrong sign | found | found | found |
| time step of the moisture advection 0.1% too long | **missed** | found | found |
| accumulated rain 1% too small | found | not a part of the state | found |
| negative water clipped without making up for it | **missed** | found | found |
| surface vapour flux 1% too large (`sfcmodel = 1`) | **missed** | found | found in RICO |
| every second radiation call skipped | found | found | only in runs longer than two calls |
| factor (1 - R/cp) of the radiative heating missing | **missed** | found | found |
| random numbers depend on the decomposition (`rad_index_seeds = 1`) | **missed** | found | not used there |
| NaN in the tendency of theta at one point | found | found | not run |
| shortwave heating missing in the restart file | found | not used | not used |
| budget counts the tendencies twice | found | not used | not used |
| surface layer ignores the moving grid (`sfcmodel = 3`) | **missed** | found | not in these cases |
| large-scale cooling 1% too small | **missed** | found | found in RICO |

- The old unit tests missed 8 of the 16. They compared the model mostly with itself, so an error in both runs went unseen. CI does not have the Fortran's dumps.
- **New:** `diagnostics_tests` runs twelve steps with all physics, rain, full and partial cloud, twice (both surface schemes and rain schemes), and compares
  the checksum of the state with a fixed number for each precision. It is the same on 1 to 4 ranks. Who changes results on purpose must show why and then update the number.
- The tests of background output did nothing if MPI did not offer threads. Now they fail.
- The model stops when it finds a NaN or an infinite value, at every statistics output and before every restart file, and names the fields. The sum of the dry mass refuses them too.
- Not covered by the fixed sums: ice. The microphysics tests replay columns with ice from the Fortran.

## Open

Each has an [issue](https://github.com/mahf708/cm1k/issues).

- [19](https://github.com/mahf708/cm1k/issues/19) Decide: correct the 7.2% of sunlight that CM1 loses under a low model top?
- [20](https://github.com/mahf708/cm1k/issues/20) MAGPIE case: forcing, nudging, SST and input files
- [21](https://github.com/mahf708/cm1k/issues/21) Rehearse an interrupted full-size run
- [22](https://github.com/mahf708/cm1k/issues/22) Budget of water and energy: how well does the model conserve?
- [23](https://github.com/mahf708/cm1k/issues/23) Output still missing: budgets, CAPE, reflectivity, cloud fraction
- [24](https://github.com/mahf708/cm1k/issues/24) Radiation in single precision: some cloudy columns share their random samples
- [26](https://github.com/mahf708/cm1k/issues/26) Why 77% efficiency on 512 Frontier nodes?
- [27](https://github.com/mahf708/cm1k/issues/27) Faster halo exchange
- [28](https://github.com/mahf708/cm1k/issues/28) Cheaper radiation: coarser or alternating columns
- [29](https://github.com/mahf708/cm1k/issues/29) Write output while the model runs on
- [30](https://github.com/mahf708/cm1k/issues/30) BOMEX: what is the state of the stock random numbers?
- [31](https://github.com/mahf708/cm1k/issues/31) BOMEX: 1.2% more TKE in double-precision members, chance or not?
- [32](https://github.com/mahf708/cm1k/issues/32) Does rain depend on the time step, or is it chance?
- [33](https://github.com/mahf708/cm1k/issues/33) Ice together with Seifert-Beheng rain was only tested on synthetic columns
- [34](https://github.com/mahf708/cm1k/issues/34) Traps copied from CM1
- [35](https://github.com/mahf708/cm1k/issues/35) Tests of the tests
- [36](https://github.com/mahf708/cm1k/issues/36) Licence

## Where it is

`W/audit` ([LOCATIONS](../LOCATIONS.md)): `exact/` and `exact1/` (Fortran with the exact sum, dumps of 16 or 64 ranks and merged to one),
`exactmv/` (moving grid), `runs/radout/` (`f_sp`, `f_dp` Fortran, `h_*` cm1k on CPU, `g_*` on A100), `runs/gpuval/`, `runs/val_*`, `runs/ut*`, `gpucheck.sh`.
CPU work ran in the m5451 pool (tasks `*-audit-*`). `logs/` has the results: `gpucheck.log`, `gpuranks.log`, `3s_*` and `pairs_*` (statistics), `nompi.log`; `runs/gpudp/` the state before the fix, `runs/prof/` the CPU slowdown,
`runs/radout/cmpfinal_*` the output tables.
GPU: 63543372, 63544814, 63545547, 63546366 (m1867_g, one A100, 40 minutes in all).
`runs/radout/f_dp_oldbuild` is the Fortran run of the wrong turn.
