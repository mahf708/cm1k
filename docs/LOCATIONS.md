# Where the work is

Everything below is on NERSC Perlmutter, user `mahf708`, project `m5451`
(the ALCC allocation). Scratch (`/pscratch`) is purged after a period of
inactivity; anything that must survive is copied to CFS.

Access for Maria (`mchinita`), checked 19 Dec 2026 from the permission bits
(not by logging in as her): everything below is readable by any NERSC user
except Naser's home. She is not in group m5451, so she cannot list
`/global/cfs/cdirs/m5451` itself, but the full paths below open. Note that the
scratch copies include the code of the private cm1-ucla repo.

Scratch is purged: for anything lasting, use the CFS paths.

W = `/pscratch/sd/m/mahf708/cm1port` (scratch), C = `/global/cfs/cdirs/m5451/mahf708/cm1port` (CFS, kept).

| Path | What it holds | Size (19 Dec) | Maria can read |
|---|---|---|---|
| `W/WORKLOG.md` | Command-level work log of every session on Perlmutter. Start here. | 12 KB | yes |
| `W/logs/` | Build logs, Makefile diffs, `cm1dump.patch`, comparisons, codex and agy reviews | 620 KB | yes |
| `W/runs/` | BOMEX and RICO runs and reference dumps (`bomex_smoke`, `bomex_dump`, `rico_dump`, cloudy windows to come) | 20 GB | yes |
| `W/build/` | Oracle builds; `build/sp/run/cm1.exe` and `build/dp/run/cm1.exe` | 1.1 GB | yes |
| `W/tools/` | Build and comparison scripts (`cmpdump.py`) | 80 KB | yes |
| `W/env_cpu.sh` | Modules for the GNU CPU builds | small | yes |
| `W/pool-cpu/` | CPU task pool; protocol in its `OPERATING.md`; Slurm job 63493515 (24 nodes, 48 h, m5451) | 164 KB | yes |
| `W/dyncore/` | Dynamics port: `oracle/` (stage dumps), `build/` (`mk_cuda.sh`), `validate/` and `gpu/` (logs), `review/` | 0.7 GB | yes |
| `W/micro/` | Morrison port: `build/` (`mkcpu.sh`, `mkgpu.sh`), synthetic ice columns `synth_{sp,dp}`, test logs `log2_*`, reviews in `t/` | a few GB | yes |
| `W/runs/stage_dump/` | Fortran dumps after each part of a step, used by `cm1k_validate`; `case.sh` makes them | 35 GB | yes |
| `W/env_gpu.sh` | Modules for the CUDA builds | small | yes |
| `W/cm1-ucla/` | Unmodified clone of cm1-ucla (78c10fc) | 162 MB | yes |
| `W/cm1-ucla-dump/` | cm1-ucla copy with the full-precision state dump (`cm1dump.F`), not committed | 113 MB | yes |
| `W/cm1-old/` | Clone of mahf708/CM1 (earlier exploratory port), all branches | 55 MB | yes |
| `C/reference/` | Reference dump archives (tar + checksums): `bomex_dump`, `rico_dump` | 19 GB | yes, by full path |
| `C/logs/` | Kept copy of the work log, patches and tools | 243 KB | yes, by full path |
| `/global/homes/m/mahf708/cm1port-logs/` | Same copy in Naser's home | 243 KB | no (home is private) |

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
