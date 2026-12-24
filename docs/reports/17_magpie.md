# The MAGPIE composite case, `testcase = 17` (22 Dec 2026)

[Issue 20](https://github.com/mahf708/cm1k/issues/20). The case's profiles, forcing, nudging and namelist are unpublished, so this report gives code,
tests and agreement, and no profile, setting or result of the case. How to run it, for those with access: [MAGPIE.md](../MAGPIE.md).

**Verdict:** cm1k runs the case from its own files and has the same bits as the Fortran in every model field compared, on a CPU, in both precisions.
With made-up inputs GPUs give the bits of the CPU. The case itself has the same checksums on Frontier's GPUs and CPUs, and a 20 m pilot of
twelve model hours ran on 256 GPUs (last section). Not done: a comparison of a long run with the Fortran's statistics.

## Reference

| | Commit |
|---|---|
| Fortran | `mchinita/cm1-ucla` main, `a80574e` (private), with `fix_clip_water = 1` in cm1k (the default since 23 December) |
| the same before the negative-condensate fix | `mchinita/CM1_ASR_CPs` main, `495464c` (private) |
| cm1k before the port | `58f4975` |

Between the two, the model code differs only by the fix for negative condensate (`cm1-ucla` `c07c3ce`), which cm1k has as `fix_clip_water`.
The table below is for `495464c`. The first three rows and the rain run were repeated with `a80574e` on 23 December, with the same counts,
except that the rain run now has 32 x 32 columns and five times to step 1000 (100 of 100, single and double).

## What was ported

| Part | Fortran | cm1k |
|---|---|---|
| Start from theta and vapour (`isnd = 7`), theta_l and total water with `snd_thl_qt = 1` | base.F | `share/cm1k_sounding`, `init/cm1k_init.cpp` |
| Random perturbations, `pert_ztop`, `pert_th_amp`, `pert_qv_amp` | init3d.F | `init/cm1k_init.cpp` |
| Forcing, nudging and SST from files with a series of times (`do_lsforce_tv`, `do_lsnudge_tv`, `do_sst_tv`) | lsforce_tv.F | `share/cm1k_profile_file`, `driver/cm1k_time_varying`, `surface/cm1k_surface.cpp` |
| Damping to the domain mean (`irdamp = 2`) | solve1.F | `dynamics/cm1k_dyncore.cpp` |
| Domain means of u, v, theta, vapour | testcase_simple_phys.F, `get_avg_uvtq` | `dynamics/cm1k_means` |
| RRTMG sees the sounding above the model top | radiation_driver.F | `background_above`, now also for theta and vapour |
| 12 nudging profiles in the diagnostics file | domaindiag.F | `io/cm1k_domaindiag.cpp` |

`Process` and the `Forcing` columns already covered the prescribed tendencies, subsidence and geostrophic wind. Three things were missing: a hook before the
tendencies (`Process::prepare`), domain means that feed back on the solution, and a search path for input files (`--input-dir`).

The means are the one deliberate difference. The Fortran sums them in the order of the points and ranks, so its last bit can depend on the number of
ranks. cm1k uses exact sums. In single precision both round to the same number (a mismatch needs the mean within about 1e-14 of the midpoint
of two floats). In double precision the Fortran reference gets the same exact sums (`oracle/build_asr.sh dp`).

## Same bits as the Fortran?

`cm1k_validate --tol 0`, the case's own levels, sounding and forcing on 32 x 32 columns (rain variant: 16 x 16), all physics, gfortran 13.3 and GCC on a 4-core x86 machine.
"Altered" replaces forcing, targets and SST by profiles that change at 9, 13, 14, 24, 26, 30 and 31 s, to test the interpolation in time.

| Run | Precision | Start | Stages of a step | Radiation call | Free run from cm1k's own start |
|---|---|---|---|---|---|
| The case, dt 2 s | single | 50 of 50 | steps 1, 2, 12: 379 of 379 | 49 of 49 | steps 1, 2, 12: 60 of 60 |
| the same | double | 50 of 50 | 379 of 379 | 49 of 49 | 60 of 60 |
| Altered, 36 s | single and double | 50 of 50 each | steps 5, 7, 13: 372 of 372 each | in the free run | 7 times to step 18: 140 of 140 each |
| The case, `adapt_dt = 1` | single | | | in the free run | steps 1, 15, 30: 60 of 60 |
| The case, one hour, clouds | single, 2 ranks against 3 | | | in the free run | minutes 15, 30, 45, 60: 80 of 80 |
| Altered sounding and perturbations, 30 minutes, rain at the ground | single | | | in the free run | minutes 15 and 30: 40 of 40 |

"Start" is 50 columns and fields: grid, base state, forcing, state. A stage check starts each part of the step (tendencies, dynamics, microphysics,
end of step, surface, turbulence) from the Fortran's input. No round-off had to be tolerated, so there is nothing to divide into numerical differences and errors.

**Profiles, budgets, clouds and rain.** `oracle/cmpcm1nc.py` on the netCDF files of the one-hour and rain runs: 110 of 110 shared statistics agree
within 1e-5. Of 409 shared profile variables, 400 (one hour) and 402 (rain) do. Among those are the 58 for cloud water, rain, cloud fraction, water paths, surface rain and nudging, which agree
within 1.2e-7. The Fortran's budgets term by term (`thb_hadv` and so on) are not compared, because cm1k writes fewer and wider terms; the state they belong to is the same. Above 1e-5 are the resolved TKE (3 variables, up to 1%: CM1 averages two time levels) and third moments in
single precision (up to 3e-3), both explained in [report 06](06_io.md); reflectivity (4e-5) in the rain run; and the lifting condensation level and
convective inhibition (3e-5 and less) in the one-hour run. These are formulas of the output, not of the model: the state behind them has the same bits.

cm1k's own budgets (`budgets = 1`) close with forcing and nudging on: over 60 s of the altered run in double precision the terms for theta, vapour, u and v add up to
the change within 3e-8 of it. Nudging is counted with the large-scale forcing. The dry mass drifts by less than 3e-8.

**Restart.** With the altered files, restarted at 12 s and run to 36 s across changes of the forcing, the targets and the SST:
- cm1k, written on one rank, continued on two: the same checksum at every step and of the whole restart state;
- Fortran: 134 of 134 arrays identical at the end.

One false alarm on the way: the first free runs differed by about 1e-5 K after one step. The validator had switched `rad_full_sun` off, as it must for old
references; `495464c` has it on. Only the validator changed.

## Tests with made-up data

`tests/driver/time_varying_tests.cpp`, on 1 to 4 ranks, with profiles that are linear in height (`tests/share/tv`). They need no private file and run in CI.

| What | How |
|---|---|
| File format | 16 kinds of broken file; the message names file and line and never repeats what the line holds |
| Missing or empty file | each of the five: path, reason, where cm1k looks |
| Interpolation | at, just before and between the file's times and heights; an error outside |
| Forcing | all seven columns at every level and seven times against the formula, in SI units, minus the speed of the grid |
| Nudging | tendency = -rate (mean - target) over six steps across a time of the file; a rate that would overshoot |
| Domain means | equal on any number of ranks; NaN is an error |
| Start | theta, wind and vapour of the sounding, amplitude and height of the perturbations |
| Restart | written before and continued past a time of every file, on the same ranks and on one |
| Settings that do not go together | 20 combinations are refused |

All 45 ctest entries pass on a CPU in single and in double precision, and all 44 of `c2e259f` on Frontier's MI250X (1 to 4 GPUs, job 6223313).
The made-up case, 20 steps on 18 x 16 x 60 and 48 x 48 x 60 across changes of forcing, targets and SST, has the same checksums at every step and of the restart state on 1 and 4 GPUs and on 1 and 4
CPU cores, in both precisions. Changes since then are in input checks, restart checks, a test and scripts; the kernels are the same. The test that compares twelve steps with fixed sums passes unchanged, so the other cases keep their bits. SS11,
which shares the changed sounding code, was compared with `f18f4d5` again (16 x 16 x 160, single): start 50, stages 379, radiation 95, free run to step 21 80, all identical.

## Differences and open points

1. ~~The case itself has not run on a GPU.~~ Done on 24 December, see the pilot.
2. `hf_*` output is not ported. With an adaptive step it also changes the step, so a comparison bit for bit needs it off in the Fortran.
3. `dbz` in the diagnostics file at t = 0: the Fortran writes 0, cm1k the reflectivity of clear air. No effect on the run.
4. Variables of the profiles file that only the Fortran writes: budgets of w, conditional budgets, column precipitation by species and some surface-layer scales, as before. cm1k also has no `output_coldpool` and `dissten`.
5. The largest comparison with the Fortran is 32 x 32 columns. Neither the organization of the clouds nor the time step under deep updraughts can be judged from that.
6. The ice code was not tested here. It has its own comparisons ([report 02](02_morrison.md)).
7. The Fortran perturbs the start of this case up to a default height. cm1k has no default and asks for `pert_ztop` ([MAGPIE.md](../MAGPIE.md)).

## The 20 m pilot (24 Dec 2026)

51.2 km x 51.2 km at 20 m, 2560 x 2560 columns on the case's own levels, twelve model hours, adaptive step, single precision, cm1k `984dc5a`,
32 Frontier nodes (256 GPUs, 160 x 160 columns each). It ran to the end, in legs of three hours joined by restart files, for **66 node-hours**, tests included.
All fields stayed finite; dry mass drifted by less than 3e-9. This report gives its cost only. Clouds and rain were still growing at the end, so the cost of a later state can differ.

**Before it, on one node:** the case on 32 x 32 columns, 120 steps, has the same checksums on 1 GPU, 4 GPUs and 4 CPU ranks, and after a restart at step 60.

| Model hours | 0 to 3 | 3 to 6 | 6 to 9 | 9 to 12 |
|---|---|---|---|---|
| Mean time step (s) | 1.76 | 1.75 | 1.65 | 1.51 |
| Wall time per step (s) | 0.274 | 0.281 | 0.272 | 0.260 |
| One radiation call (s) | 0.43 | 0.48 | 0.49 | 0.35 |

| Quantity | Guessed before | Measured |
|---|---|---|
| Time step | 1 to 1.8 s | 1.5 to 1.8 s, never below 1.28 s; it shortens as the clouds deepen |
| Wall time per step | 0.21 s, scaled from [report 10](10_scaling.md) to these levels | 0.26 to 0.28 s, a third more: the estimate left out the acoustic steps (below) |
| Extra cost of clouds per step | 27% | about 0.03 s (Morrison, some advection), 10%. The time per step hides it, because the shorter steps with clouds have fewer acoustic steps |
| Load balance | slowest GPU 20 to 40% above the mean | **4%**, over 100 cloudy steps after hour 12 |
| Memory per GPU | about 10 GiB | not measured in the pilot; 21.4 of 64 GiB on one node with 6 times the columns per GPU |
| Files | | about 1 TB in all; a snapshot in 4 s and a restart file in 9 s, both at 21 GB/s |

- **Why the estimate was low.** The number of acoustic steps per time step follows dt/dx. The pilot took 40 to 54; the RICO-like runs of report 10 took 30, and the estimate
  scaled them by points alone. With equal counts the two cases cost nearly the same (clear sky, one GPU, 160 x 160 columns, the same levels, 200 steps, job 6226418):

  | Run | Acoustic steps | Time per step (s) | Without radiation (s) |
  |---|---|---|---|
  | MAGPIE, 1.7 s | 52 | 0.215 | 0.207 |
  | RICO, 3.4 s (40 m) | 52 | 0.236, 0.241 | 0.196, 0.201 |
  | MAGPIE, 1 s | 30 | 0.146 | 0.142 |
  | RICO, 2 s (40 m) | 30 | 0.157 | 0.136 |

  So a step costs about 3.1 ms per acoustic step plus 0.05 s here. Clouds add about 0.03 s, and eight GPUs on a node about 0.02 s over one. That gives 0.26 s at 1.7 s, as measured.
  At 20 m there are about 30 acoustic steps per second of model time whatever the time step, so a longer time step saves only the rest.
- Forcing, nudging and damping to the mean cost 3%. The domain means behind them run one small kernel per level, 12 ms per step with the timer on; one kernel for all levels could save up to 5%. Not done.
- On one node, 400 x 400 columns per GPU took 1.50 s per step and 160 x 160 took 0.237 s: 6.3 times the time for 6.25 times the columns. Memory allows the
  larger tile, so a run may use fewer nodes for the same node-hours and take longer.
- 200 km x 200 km with the same share per GPU is 16 times the columns: about 1000 node-hours for twelve model hours on 512 nodes, if the time per step
  holds there. That is an extrapolation.
- The input files and all output are in a directory that only its owner can read.
