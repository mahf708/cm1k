# Where the work is

Everything below is on NERSC Perlmutter, user `mahf708`, project `m5451`
(the ALCC allocation). Scratch (`/pscratch`) is purged after a period of
inactivity; anything that must survive is copied to CFS.

Access for Maria (`mchinita`), checked 19 Dec 2026 from the permission bits
(not by a login): everything below is readable by any NERSC user
except Naser's home. Maria is not in group m5451, so a listing of
`/global/cfs/cdirs/m5451` itself fails, but the full paths below open. Note that the
scratch copies include the code of the private cm1-ucla repo.

W = `/pscratch/sd/m/mahf708/cm1port` (scratch), C = `/global/cfs/cdirs/m5451/mahf708/cm1port` (CFS, kept).

| Path | What it holds | Size (19 Dec, some have grown) | Maria can read |
|---|---|---|---|
| `W/WORKLOG.md` | Command-level work log of every session on Perlmutter. Start here. | 12 KB | yes |
| `W/logs/` | Build logs, Makefile diffs, `cm1dump.patch`, comparisons, codex and agy reviews | 620 KB | yes |
| `W/runs/` | BOMEX and RICO runs and reference dumps (`bomex_smoke`, `bomex_dump`, `rico_dump`; `cloudy_ref`, `stage_dump`, `routine` and `ens` have their own rows below) | 20 GB | yes |
| `W/build/` | Oracle builds; `build/sp/run/cm1.exe` and `build/dp/run/cm1.exe` | 1.1 GB | yes |
| `W/tools/` | Build and comparison scripts (`cmpdump.py`) | 80 KB | yes |
| `W/env_cpu.sh` | Modules for the GNU CPU builds | small | yes |
| `W/pool-cpu/` | CPU task pool; protocol in its `OPERATING.md`; Slurm job 63493515 (24 nodes, 48 h, m5451) | 164 KB | yes |
| `W/dyncore/` | Dynamics port: `oracle/` (stage dumps), `build/` (`mk_cuda.sh`), `validate/` and `gpu/` (logs), `review/` | 0.7 GB | yes |
| `W/dyncore/validate/init4/`, `W/dyncore/gpu/{init1,init3,ab,scale2}/` | Logs of the initial-state, driver, halo, restart and multi-node tests ([report 03](reports/03_driver.md)); `task.sh` is what ran | 2 GB | yes |
| `W/runs/stage_dump/dyn_{sp,dp}_n16/`, `W/runs/{bomex,rico}_dump/ref_{sp,dp}_n16/` | 16-rank Fortran dumps with halos, for `cm1k_validate ... halos` | in the rows above and below | yes |
| `W/micro/` | Morrison port: `build/` (`mkcpu.sh`, `mkgpu.sh`), synthetic ice columns `synth_{sp,dp}`, test logs `log2_*`, reviews in `t/` | a few GB | yes |
| `W/sgs/` | Surface layer and turbulence port: `build/` (`mkcpu.sh`, `mkgpu.sh`), Fortran references for other options (`ref/` 16 ranks, `ref1/` one rank and ice columns), test logs `logs/`, `gpu3/`, reviews `review/` | 125 GB | yes |
| `W/rad/` | Radiation port ([report 07](reports/07_rrtmg.md)): builds (`mk_{cpu,cuda}.sh`), `final3/`, `exact/`, `couple/`, `cost/`, reviews | not measured | yes |
| `W/io/` | Output tests ([report 06](reports/06_io.md)), see "Output tests" below | not measured | yes |
| `W/audit/` | Audit of 20 Dec ([report 12](reports/12_audit.md)): `fix/` (worktree of the fixes), `mk.sh`, `mkgpu.sh`, `exact/` (16- and 64-rank Fortran dumps with the exact dry-mass sum), `runs/` (logs), `review/` (codex and agy) | not measured | yes |
| `W/issues/` | Issues 20 to 35 (20 Dec): `cm1k/` (worktree), `mk.sh`, `mkgpu.sh`, `gpucheck*.sh`, `tasks/` (all job scripts), `outref/` (Fortran runs with the new output), `leak/` (24 h budgets), `dt/` (time steps), `runs/`, `review/` (codex and agy) | not measured | yes |
| `W/sgs/oracle_exact/`, `W/build/exact_dp/` | Fortran in double precision with the exact dry-mass sum. **Use the first.** `exact_dp` is an early test build that also rounds the domain means; it is not a reference | small | yes |
| `W/restart/` | Restart files ([report 05](reports/05_restart.md)): `cm1k/` (clone), `mkcpu.sh`, `mkgpu.sh`, `cases/` (test scripts and runs), `bw/` (speed; large files), `logs/`, `review/` | 1.5 TB of test files, deletable | yes |
| `W/speed/` | A100 speed work ([report 11](reports/11_a100_speed.md)): `bench.sh`, `giga.sh`, `gputest.sbatch` (all A100 checks), `ktimer/` (kernel timer), `val/` (tested binaries), `runs/` (logs) | not measured | yes |
| `W/cases/` | Full BOMEX and RICO ([report 08](reports/08_bomex_rico.md)): `cm1k/` (clone), `ref/` (Fortran with `adapt_dt = 1`; `*_g` one-rank dumps; `*_dpx` with the exact dry-mass sum), `runs/` (step-by-step checks, A100 runs), `ens/` (cm1k members), `fig/` (scripts), `mkcpu.sh`, `mkgpu.sh` | 45 GB | yes |
| `W/runs/stage_dump/` | Fortran dumps after each part of a step, used by `cm1k_validate`; `case.sh` makes them | 35 GB | yes |
| `W/env_gpu.sh` | Modules for the CUDA builds | small | yes |
| `W/cm1-ucla/` | Unmodified clone of cm1-ucla (checked out at 78c10fc) | 162 MB | yes |
| `W/cm1-ucla-e640474/` | Worktree of that clone at e640474 (21 Dec) | 113 MB | yes |
| `W/build/oracle6_sp/` | Fortran oracle at e640474, single precision, with the dump hooks | not measured | yes |
| `W/issues/sun/` | Issue 19 follow-up (21 Dec): `ref/` e640474 references with `rad_full_sun = 1` and a start at 13:30, `frun/` SS11 by day in the Fortran (`fss.sh`, 4 members with `rad_full_sun` 0 and 1), `ana/ss11.py` | not measured | yes |
| `W/cm1-ucla-dump/` | cm1-ucla copy with the full-precision state dump (`cm1dump.F`), not committed | 113 MB | yes |
| `W/cm1-old/` | Clone of mahf708/CM1 (earlier exploratory port), all branches | 55 MB | yes |
| `C/reference/` | Reference dump archives (tar + checksums): `bomex_dump`, `rico_dump` | 19 GB | yes, by full path |
| `C/logs/` | Kept copy of the work log, patches and tools | 243 KB | yes, by full path |
| `/global/homes/m/mahf708/cm1port-logs/` | Same copy in Naser's home | 243 KB | no (home is private) |

## Reference data for the component ports

Format: `oracle/README.md`, sections "Format", "Stages", "Surface layer and subgrid turbulence" and "Morrison microphysics".
Extra archives are tar files with `SHA256SUMS`. BOMEX and RICO are warm: only the supercell has ice, snow and graupel.

| For | Scratch | CFS archive | Contents |
|---|---|---|---|
| Dycore, surface layer, subgrid turbulence (cloudy states) | `W/runs/cloudy_ref/{bomex,rico}_{sp,dp}/` | `C/reference/cloudy_stages/*.tar` (27 GB) | One-rank cases (`namelist.input`, `dump/`) for `cm1k_validate <case> stages N...`. States 0, BOMEX 1200 1201 1210 1300, RICO 2880 2881 2890 2980; stages `.s1 .s2 .mp .s3 .sgs` at BOMEX 1201 1210 1300, RICO 2881 2890 2980 |
| Surface layer and turbulence: `.s3` (input), `.sgs` (output) | same directories | same | 85 arrays and all settings; grid and base state in `step_N` |
| Surface layer with `sfcmodel=3` (SS11, MAGPIE) | `W/runs/cloudy_ref/rico_sfc3{z,c,s}_{sp,dp}/` | `C/reference/cloudy_stages/rico_sfc3*.tar` (states, `.s3`, `.sgs` only) | One-rank cases. z: fixed roughness, c: Charnock, s: cold water. Steps 1 100 2881 2890 2980 (s: 1 100 400) |
| Morrison with ice, SP and DP | `W/runs/cloudy_ref/supercell_{sp,dp}/morrison/step_000{225,300,600,900}/{in,out}` | `C/reference/routines/morrison_supercell_{sp,dp}.tar` | Arguments of `MP_GRAUPEL`, 120x120 columns |
| Whole steps with ice | `W/runs/cloudy_ref/supercell_{sp,dp}/dump` | `C/reference/cloudy_stages/supercell_{sp,dp}.tar` | One-rank cases: states 0 224 225 299 300 599 600 899 900, all stages at 225 300 600 900. `cm1k_validate <case> stages N...` reads them since the Morrison ice check of 19 Dec (no large-scale forcing in this case) |
| Moving domain (`imove=1`) | `W/runs/cloudy_ref/rico_mv{100,50}_{sp,dp}/` | `C/reference/cloudy_stages/rico_mv*.tar` | One-rank cases, RICO with `sfcmodel=3` moving at (-9.9, -3.2) m/s, dx 100 m and 50 m. Steps 1 100 2881 2890 2980, all stages |
| Surface translation (`movesfc`) | `movesfc/step_*/{in,out}` in the two cases above and in `ss11_{sp,dp}` | `C/reference/routines/movesfc_{sp,dp}.tar` | The moved surface fields before and after |
| Double precision, all bits | `W/audit/exact/{bomex,rico,dyn,dynz,cecd3}_x16`, `radset_x64` | not archived; `oracle/README.md` says how to remake them | Stage dumps of a Fortran with `exact_mass.patch`. cm1k must match with `--tol 0` on any number of ranks |
| RRTMG, longwave and shortwave | `W/runs/cloudy_ref/{rico_radday,rico_raddusk,rico_radset,ss11}_{sp,dp}/rrtmg/step_*/{in,lw,sw,out}` | `C/reference/routines/rrtmg_{sp,dp}.tar` | Arguments and results, 128x128 (SS11: 64x64) columns; also the tables (4-byte in `sp`, 8-byte in `dp`) |
| Whole steps with radiation | the same directories, `dump/` | `C/reference/cloudy_stages/{rico_radday,rico_radset,ss11}_{sp,dp}.tar` (`radday` without `.s1 .s2 .mp`) | One-rank cases. `ss11` is the Sandu and Stevens case on a small grid |
| Radiation with ice clouds | `W/runs/cloudy_ref/superrad_{sp,dp}/` (`rrtmg/step_000{300,600,900}`, `dump/` at 0 1 and around 300 600 900) | `C/reference/routines/rrtmg_superrad_{sp,dp}.tar`, `C/reference/cloudy_stages/superrad_{sp,dp}.tar` | The supercell over water with RRTMG every 60 s, 120x120 columns, 40 levels; made by `W/rad/69-cm1k-rad-ice-{sp,dp}.sh` |
| Morrison: hail, SS11, RICO with Seifert-Beheng rain | `W/runs/cloudy_ref/{supercell_hail,ss11,rico_irain1}_{sp,dp}/morrison/` | `C/reference/routines/morrison_hail_ss11_irain1_{sp,dp}.tar`; whole steps with hail: `cloudy_stages/supercell_hail_{sp,dp}.tar` | Arguments of `MP_GRAUPEL` |
| RRTMG tables for DP builds | `W/build/rrtmg_dp_tables/` | in `rrtmg_dp.tar` | made by `oracle/rrtmg_tables_dp.py` |
| Morrison, SP | `W/runs/routine/rico_sp_n64/merged/morrison/step_00{2881,2890,2930,2980}/{in,out}` | `C/reference/routines/morrison_rico_sp.tar` | Arguments of `MP_GRAUPEL`, 128x128 columns |
| Morrison, DP | `W/runs/routine/rico_dp_n16/merged/morrison/...` (same steps) | `C/reference/routines/morrison_rico_dp.tar` | same. Replaced 19 Dec 14:20 PT: in copies made before that, `dt`, `dx` and the constants in `scalars.txt` are 16 times too large (arrays are right) |
| Per-rank originals, BOMEX Morrison arguments | `W/runs/routine/{t,o}_*/dump` | not archived | `W/runs/routine/stale_*` and `t_rico_dp_n64` came from an outdated build: do not use |

Checked: the dump code leaves the model's results bit-identical; the original routines, called on the dumped inputs, reproduce the dumped
outputs bit for bit (BOMEX and RICO, SP and DP); `cm1k_validate` at the version of PR 4 gives 123 of 123 comparisons identical on each of
the four cloudy cases, and all comparisons (205 or 123) identical on the six `rico_sfc3` cases
and on the `rico_mv*`, `rico_radday`, `rico_raddusk` and `rico_irain1` cases. On `rico_radset_dp` 3 fields of `solve2` differ in the last bit (relative 1e-16), because
this Fortran build does not have the exact dry-mass sum; with it all are identical ([report 12](reports/12_audit.md)).
`cm1k_validate` runs the supercells (graupel and hail) and `ss11` (`testcase=16`) too.

## Seed ensembles

Full-length runs for the statistical tests ([report 00](reports/00_fortran_ensembles.md)).

| What | Scratch | CFS |
|---|---|---|
| Members, mean and spread (netCDF), and the printed table | `W/runs/ens/{bomex_ensemble48,rico_ensemble16}.{nc,txt}` | `C/reference/ensembles/`, same names |
| BOMEX runs: `bomex_m01` to `m48`; `m00` and `bomex_stock` (stock random numbers; seed build and unmodified build); `bomex_m01_rst` (stopped and resumed) | `W/runs/ens/bomex_*` | `C/reference/ensembles/bomex_seed_ensemble_sp.tar` (10 GB) |
| BOMEX, stock random numbers with eight other first time steps | `W/runs/ens/bomex_m00_dt*` | `bomex_stock_dt_variants_sp.tar` |
| RICO runs: `rico_m01` to `m16`, `m00`, `rico_stock`, `rico_m01_rst` | `W/runs/ens/rico_*` | `rico_seed_ensemble_sp.tar` |
| Builds | `W/build/seed_sp` (seed hook), `W/build/sp` (unmodified) | no; `oracle/build_seed.sh` |

Each run directory has the namelist, `namelist.diff` against the stock one, `legs.txt` (when it ran, return code),
the log, all output and the restart files.

## Fortran oracle build (summary)

- Source: cm1-ucla at `e640474` (before 21 Dec: `78c10fc`). Toolchain: PrgEnv-gnu 8.7.0, gfortran 14.3.0,
  cray-mpich 9.1.0, cray-netcdf-hdf5parallel 4.9.2.3.
- Flags: `-ffp-contract=off`, no fast-math. Double precision needs a
  Makefile-only change (RRTMG longwave hard-codes `REAL(4)`; MPI reals set to 8
  bytes); the diff is in `logs/`.
- The model's own output and restarts are 4-byte reals even in double
  precision, so comparisons use the `cm1dump` state dumps.

## Output tests

`W/io`: `cmp/` (netCDF files of cm1k on CPU), `gpu/` (on A100), `unit/`, `bench/` (PnetCDF, netCDF-4 and ADIOS2 write rates),
`cls/` (full BOMEX and RICO runs with cloud averages), `mini/` (reproducer of the PnetCDF zero-writing bug), `review/`. Compare two files with `oracle/cmpcm1nc.py REF NEW`.

`W/audit/runs/radout/{f,h,g}_{sp,dp}`: RICO with radiation on a moving grid, 1800 s, Fortran (`f`), cm1k on CPU (`h`) and A100 (`g`): radiation fluxes, heating and both rain totals.

## Frontier (OLCF)

`F = /lustre/orion/cli115/proj-shared/mahf708/cm1k`, project `cli115`, `debug` or `normal` QOS. Members of cli115 can read it.

| Path | What it holds |
|---|---|
| `F/cm1k/`, `F/build/{hip,main,tune}_{sp,dp}`, `F/build/oracle_{sp,dp}` | Clone, HIP builds (first, with PR 11 and 12, tuned), Fortran builds |
| `F/cm1k-exp/`, `F/build/exp_sp`, `F/kt/` | Copy with run-time switches for tiles and solver; kokkos-tools |
| `F/runs/routine/`, `F/runs/cloudy_ref/` | Fortran cases made on Frontier (196 GB); can be remade with `scripts/frontier/validate_job.sh` |
| `F/scale/{jobs,logs,runs,bin,cm1k}` | Runs at full size, to 512 nodes: scripts, results, binaries, clone ([report 10](reports/10_scaling.md)) |
| `F/scale/oracle/build/exact_dp`, `F/scale/runs/val_6206972/{fortran,one}` | Fortran in double precision with the exact dry-mass sum, and its dumps (142 GB): cm1k must match with `--tol 0`. Remake with `scripts/scaling/val18.sh` |
| `F/tera/{jobs,logs,runs,bin,review,cm1k}`, `F/tera/build_{sp,dp}2` | Work for 1e12 points ([report 13](reports/13_tera.md)) |
| `F/subcloud/{runs,ana,jobs}` | BOMEX on 25.6 km for the subcloud pattern ([report 15](reports/15_subcloud_cells.md)), about 150 GB, of which 109 GB are restart files |
| `F/tkeshear/{ana,jobs,logs,runs}` | `tke_shear` against the Fortran and its ensembles ([report 04](reports/04_turbulence_surface.md)), 95 GB |
| `F/smag/{src,build*,runs,logs,ana,review}` | `sgsmodel = 2` against the Fortran, RICO for 6 h ([report 04](reports/04_turbulence_surface.md)), 126 GB |
| `F/shells/{src,build-hip,jobs,logs,r100}` | Subsiding shells of Mulhern et al. (2026): clone, build, runs at 100 m (`scripts/shells/`) |
| `F/gate_rce/{src,build-hip2,runs,jobs,review}` | GATE and RCE: clone, build, runs ([report 18](reports/18_gate_rce.md)) |
| `F/magic/{runs78,runs78_solo,ana,papers,review}` | MAGIC Leg 15A: runs, analysis, published figures read off ([report 25](reports/25_magic.md)) |
| `F/runs/{val,perf,prof,tri,ipc}_<job>/`, `F/logs/`, `F/tools/` | Results, logs, job scripts ([report 09](reports/09_frontier.md)) |

## Other places

- MAGPIE (`testcase = 17`) Fortran: main of the private `mchinita/cm1-ucla` (`a80574e`). Input files: main of the private `mchinita/CM1_ASR_CPs`, folder `les_MAGPIE_composite`. The files are
  unpublished; no copy may be here or in a shared folder ([MAGPIE.md](MAGPIE.md)).
- Plan (living doc): https://claude.ai/artifact/QnjrBvXM9nunYYHFhZSBQm
- Earlier exploratory port: [mahf708/CM1](https://github.com/mahf708/CM1), `claude/*` branches
  (cm1k on stock CM1, double precision; see `docs/PLAN.md`).
- Port brief and papers: `CM1_port_for_Naser/` in the project files (brief dated 19 Dec 2026).
