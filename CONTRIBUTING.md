# Contributing

Rules agreed with Naser on 19 Dec 2026.

## Where to test

- **Test on Perlmutter first.** Run the full tests for any substantial
  feature on Perlmutter (project `m5451`) before opening a PR. That covers
  component tests, step tests against the cm1-ucla dumps, and GPU runs where
  relevant. Use the `debug` and `interactive` queues freely; they usually start
  in minutes. Use the CPU pool (`docs/LOCATIONS.md`) for longer runs, and Naser's
  GPU pool for GPU runs. Do not use other projects' allocations.
- **GitHub CI is a quick check only.** Actions minutes are metered. CI builds
  and runs the fast tests, and it skips docs-only changes.
- In the PR description, state what you ran on Perlmutter: the commands, the job
  ids, and where the logs are.

## PRs and main

- Minor changes (docs, small fixes) go straight to `main`. Don't open many small PRs.
- Substantial code changes go through a PR. Merge it yourself once it is
  satisfactory and CI is green. The repo deletes the head branch on merge.
- Log the work in `docs/worklog/YYYY-MM-DD.md`, and the command-level detail in
  `WORKLOG.md` under the Perlmutter work folder.
