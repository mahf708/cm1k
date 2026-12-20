# Contributing

Rules agreed with Naser on 19 and 20 Dec 2026.

## Where to test

- **Test on Perlmutter first.** Run the full tests for any substantial
  feature on Perlmutter (project `m5451`) before opening a PR. That covers
  component tests, step tests against the cm1-ucla dumps, and GPU runs where
  relevant. Use the `debug` and `interactive` queues freely; they usually start
  in minutes; put jobs smaller than a node in the `shared` queue. Use the CPU pool
  (`docs/LOCATIONS.md`) while it runs.
- **GPUs.** `m5451_g` has no hours left. Use Naser's GPU pools or `e3sm_g` when they have
  time. `m1867_g` is only for small, short tests on interactive nodes: no batch jobs, and log
  the node-hours. On Frontier use project `cli115`.
- **GitHub CI is a quick check only.** Actions minutes are metered. CI builds
  and runs the fast tests, and it skips docs-only changes. The CUDA build and its run on a
  GPU start on a PR only with the label `gpu`: set it before merging code.
- In the PR description, state what you ran on Perlmutter: the commands, the job
  ids, and where the logs are.

## PRs and main

- Minor changes (docs, small fixes) go straight to `main`, with `[skip ci]` in the commit
  message when there is nothing to test. Don't open many small PRs.
- Substantial code changes go through a PR. Merge it yourself once it is
  satisfactory and CI is green. The repo deletes the head branch on merge.
- Log the work in `docs/worklog/YYYY-MM-DD.md`, and the command-level detail in
  `WORKLOG.md` under the Perlmutter work folder.

## What a change must pass

- Single precision keeps the Fortran's bits: `cm1k_validate ... --tol 0` on the cases in
  `docs/LOCATIONS.md`, on CPU and on one GPU.
- Double precision does too, against dumps of a Fortran with `oracle/exact_mass.patch`.
- Unit tests on 1 to 4 ranks, and restarts on another number of ranks.
- `diagnostics_tests` compares the state after twelve steps with fixed sums. If it fails, the change altered results. If that is intended, first run the
  comparison above, then put the sums that the test prints into `tests/driver/diagnostics_tests.cpp` and say why in the PR.
- Read the result, not the exit code of the job: `cm1k_validate` ends with `PASS` or `FAIL`.
- A claim in a report names the run or the file behind it. What was not tested is listed as
  open, and what stays open gets an [issue](https://github.com/mahf708/cm1k/issues).
