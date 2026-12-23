# Plan

The living version is the plan doc: https://claude.ai/artifact/QnjrBvXM9nunYYHFhZSBQm.
This file records the phases and the decisions, so they are versioned with the code.

## Phases (each ends on a test result or a decision)

| Phase | State on 20 Dec 2026 |
|---|---|
| 0. **Decisions and setup.** Grid, machines, precision, repo, logging | done |
| 1. **Consolidate cm1k on the cm1-ucla oracle.** Retarget every test to cm1-ucla dumps; port the UCLA changes that act in our cases | done (reports 01 to 04) |
| 2. **BOMEX and RICO correctness** (brief tests 1 to 4, then SS11) | tests 1 to 4 passed (reports 01 to 04, 08). SS11: its microphysics, radiation and surface translation pass on dumped input; the case runs since 22 Dec ([report 14](reports/14_ss11.md)); 72 h on the production grid agree with the six models of de Roode et al. (2016) in cloud cover; not compared with 72 h of the Fortran there |
| 3. **MAGPIE physics and I/O** (RRTMG, sfcmodel 3, moving grid, testcase 17, parallel output; tests 5 and 6) | physics, output and restart done (reports 04 to 07). `testcase = 17` waits for its inputs ([cm1-ucla issue 4](https://github.com/mchinita/cm1-ucla/issues/4)) |
| 4. **Performance and scaling** (test 7) and a costed production plan | scaling to 4096 GPUs and a first cost estimate done with RICO-like forcing (reports 09 to 11); to repeat with the MAGPIE case |
| 5. **Production** on the ALCC allocation (test 8, MAGPIE giga-LES runs, data plan) | not started |
| 6. **Generality, release, papers** (test 9, merge, model paper, science papers) | not started |

Tests climb from coarse grids and small domains to fine and large ones.
Extreme scaling comes last.

## Before a production run

- ~~Decide `rad_full_sun`~~: on by default since 21 Dec, as in cm1-ucla `e640474` (report 07).
- Run the MAGPIE case at small size against the Fortran, then for a few hours at full size, with a restart in between.
- Set the place, date and start hour of the sun. The scaling runs used the stock RICO namelist's (36.68 N, 98.35 W, 15 May).
- Decide how often and what to write: hourly snapshots of all fields are 40 to 97 TB per simulated day at 20 m (report 10).
- Close the water and energy budget of a cloudy run (open).

## Decisions (Naser, 19 and 20 Dec 2026)

| Topic | Decision |
|---|---|
| Grids | Support all three via configuration; start with A. A: 40 m horizontal, MAGPIE 164-level stretched grid. B: 20 m horizontal, same levels. C: 20 m isotropic to 8 km. |
| Machines | Perlmutter, project m5451 (ALCC) for CPU and production; GPU tests on Naser's Perlmutter GPU pools. Since then: `e3sm_g` when it has hours, `m1867_g` for small interactive tests only, and Frontier (`cli115`) for AMD GPUs and full-size runs. LCRC Swing was not needed. |
| Base | Start from the earlier cm1k and borrow its good ideas; rewrite where it does not fit. |
| cm1x | Set aside: the goal is performance, not backend flexibility. |
| Design | Take cues from E3SM/EAMxx with Kokkos, without following it to the letter, so pieces can later move into E3SM. |
| Repo | This repo, with cm1-ucla pinned as a submodule. |
| Testing | Full tests for substantial features run on Perlmutter (debug and interactive queues, used freely) before a PR; GitHub CI is a quick check only. Minor changes go straight to main; agents merge their own PRs when ready. See `CONTRIBUTING.md`. |
| Acceptance (tests 3, 4, 6, 8) | Two parts (Naser, 20 Dec 2026, replacing "every member within ± 3σ" of the same day, which 29 of 48 Fortran BOMEX runs and 14 of 16 RICO runs fail themselves). (1) The state has the same bits as the Fortran's in single precision. (2) Independent cm1k members, at least 5, pass the 3σ check about as often as Fortran members do against the rest of their ensemble. The check: within the Fortran mean ± 3σ at every profile level and in every time-series metric. "About as often" is tested with Fisher's exact test, p > 0.05 (our reading). Details: report 08. Seeds: `cm1k_run --member N` matches the oracle's `CM1_SEED_MEMBER`. |
| Precision | `Real` is a build option; validate double against a double oracle and float against the production single-precision oracle. |
