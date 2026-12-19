# Where the work is

Everything below is on NERSC Perlmutter, user `mahf708`, project `m5451`
(the ALCC allocation). Scratch (`/pscratch`) is purged after a period of
inactivity; anything that must survive is copied to CFS or `$HOME`.

Access for Maria (`mchinita`): Naser's scratch is readable by all NERSC users.
The "Maria can read" column is filled in from permission checks; "to check"
means not verified yet.

| Path | What it holds | Kept? | Maria can read |
|---|---|---|---|
| `/pscratch/sd/m/mahf708/cm1port/` | Root of all port work on scratch | purgeable | to check |
| `.../cm1port/WORKLOG.md` | Command-level work log of every session on Perlmutter | mirrored to `~/cm1port-logs/` | to check |
| `.../cm1port/env_cpu.sh` | Modules for the GNU CPU builds | | to check |
| `.../cm1port/build/sp/run/cm1.exe`, `build/dp/run/cm1.exe` | Fortran oracle, single and double precision (unmodified source) | | to check |
| `.../cm1port/cm1-ucla-dump/` | Copy of cm1-ucla with the full-precision state dump (`cm1dump.F`), not committed | patch in `logs/cm1dump.patch` | to check |
| `.../cm1port/logs/` | Build logs, Makefile diffs, `cm1dump.patch` | mirrored to `~/cm1port-logs/` | to check |
| `.../cm1port/runs/bomex_smoke/` | 10-minute BOMEX smoke runs (SP/DP, 1 and 16 ranks) | | to check |
| `.../cm1port/runs/bomex_dump/`, `runs/rico_dump/` | Reference dumps, steps 0, 1, 10, 100 (no clouds yet) | copied to CFS | to check |
| `.../cm1port/tools/cmpdump.py` | Compares two dumps array by array | mirrored to `~/cm1port-logs/` | to check |
| `.../cm1port/pool-cpu/` | CPU task pool (protocol in its `OPERATING.md`); Slurm job 63493515, 24 nodes, 48 h | | to check |
| `/global/cfs/cdirs/m5451/mahf708/cm1port/reference/` | Safe copies of the reference dumps (tar + checksums), about 10 GB per case | yes | to check |
| `/global/homes/m/mahf708/cm1port-logs/` | Copies of the work log, patches, Makefile diffs and tools | yes | to check |

## Fortran oracle build (summary)

- Source: cm1-ucla at `78c10fc`. Toolchain: PrgEnv-gnu 8.7.0, gfortran 14.3.0,
  cray-mpich 9.1.0, cray-netcdf-hdf5parallel 4.9.2.3.
- Flags: `-ffp-contract=off`, no fast-math. Double precision needs a
  Makefile-only change (RRTMG longwave hard-codes `REAL(4)`; MPI reals set to 8
  bytes); the diff is in `logs/`.
- The model's own output and restarts are 4-byte reals even in double
  precision, so comparisons use the `cm1dump` state dumps.

## Other places

- Plan (living doc): https://claude.ai/artifact/QnjrBvXM9nunYYHFhZSBQm
- Earlier exploratory port: [mahf708/CM1](https://github.com/mahf708/CM1), `claude/*` branches
  (cm1k on stock CM1, double precision; see `docs/PLAN.md`).
- Port brief and papers: `CM1_port_for_Naser/` in the project files (brief dated 19 Dec 2026).
