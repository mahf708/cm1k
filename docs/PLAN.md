# Plan

The living version is the plan doc: https://claude.ai/artifact/QnjrBvXM9nunYYHFhZSBQm.
This file records the phases and the decisions, so they are versioned with the code.

## Phases (each ends on a test result or a decision)

0. **Decisions and setup.** Grid, machines, precision, repo, logging.
1. **Consolidate cm1k on the cm1-ucla oracle.** Bring in the useful parts of the
   earlier cm1k (mahf708/CM1 branches), retarget every test to cm1-ucla dumps,
   port the UCLA changes that act in our cases (A1 TKE fix first).
2. **BOMEX and RICO correctness** (brief tests 1 to 4, then SS11).
3. **MAGPIE physics and I/O** (RRTMG, sfcmodel 3, imove/follow_wind, testcase 17
   when it lands in cm1-ucla, parallel output; tests 5 and 6).
4. **Performance and scaling** (test 7) and a costed production plan.
5. **Production** on the ALCC allocation (test 8, MAGPIE giga-LES runs, data plan).
6. **Generality, release, papers** (test 9, merge, model paper, science papers).

Tests climb from coarse grids and small domains to fine and large ones.
Extreme scaling comes last.

## Decisions (19 Dec 2026, Naser)

| Topic | Decision |
|---|---|
| Grids | Support all three via configuration; start with A. A: 40 m horizontal, MAGPIE 164-level stretched grid. B: 20 m horizontal, same levels. C: 20 m isotropic to 8 km. |
| Machines | Perlmutter, project m5451 (ALCC) for CPU and production; GPU tests on Naser's Perlmutter GPU pool and LCRC Swing (backfill). Do not use other projects' GPU allocations (e3sm_g later, not now). |
| Base | Start from the earlier cm1k and borrow its good ideas; rewrite where it does not fit. |
| cm1x | Set aside: the goal is performance, not backend flexibility. |
| Design | Take cues from E3SM/EAMxx with Kokkos, without following it to the letter, so pieces can later move into E3SM. |
| Repo | This repo, with cm1-ucla pinned as a submodule. |
| Testing | Full tests for substantial features run on Perlmutter (debug and interactive queues, used freely) before a PR; GitHub CI is a quick check only. Minor changes go straight to main; agents merge their own PRs when ready. See `CONTRIBUTING.md`. |
| Acceptance (tests 3, 4, 6, 8) | Run at least 5 C++ members that differ only in the random seed. Each member must fall within the Fortran ensemble mean ± 3σ for every profile level and every time-series metric (Naser, 20 Dec 2026). cm1k needs a seed option matching the oracle's `CM1_SEED_MEMBER`. |
| Precision | `Real` is a build option; validate double against a double oracle and float against the production single-precision oracle. |
