# Morrison microphysics against the Fortran (19 Dec 2026)

## What was tested

The C++ port of cm1-ucla's Morrison two-moment scheme (`morrison.F`:
`GRAUPEL_INIT`, `MP_GRAUPEL`, `M2005MICRO_GRAUPEL`, `satadj2`, and the
`ptype = 5` branch of `mp_driver.F`) against cm1-ucla `78c10fc` built with GNU
14.3, `-ffp-contract=off`. Warm rain and ice, graupel or hail, both warm-rain
options (`irain` 0 Khairoutdinov-Kogan, 1 Seifert-Beheng), both equation sets.

Two kinds of test, both one call from the Fortran's own input:

- **Scheme alone** (`MP_GRAUPEL`; program `morrison_check`): temperature, 10
  species, surface rain and rate, and where dumped the fall speeds and effective
  radii.
- **Whole microphysics step** (`mp_driver`, as a process of the model; program
  `cm1k_validate stages`): also the removal of small water amounts and the
  update of theta and pressure.

| Data | Columns | Content |
|---|---|---|
| RICO, steps 2881, 2890, 2930, 2980 (4 h) | 128 x 128 x 100 | clouds and rain from the full Fortran run |
| BOMEX, steps 1201, 1210, 1300 | 64 x 64 x 75 | clouds, little rain, from the full Fortran run |
| Supercell, steps 225, 300, 600, 900 (up to 1.5 h) | 120 x 120 x 40 | deep storm with ice, snow, graupel and heavy rain, from the full Fortran run |
| Supercell with hail, same steps | 120 x 120 x 40 | the same storm run with `ihail = 1` |
| RICO with `irain = 1`, steps 2881, 2890, 2980 | 128 x 128 x 100 | clouds and Seifert-Beheng rain, from the full Fortran run |
| SS11 on a small grid, steps 1200, 4800 | 64 x 64 x 160 | stratocumulus with almost no rain, `irain = 1`, moving domain |
| 8 synthetic cases | 48 x 32 x 64 each | random columns with cloud, rain, ice, snow, graupel or hail, also negative and tiny values; time steps 1 to 60 s |

Ice is tested in two ways. The supercell is a real storm from the full Fortran
run, with up to 2.4 g/kg of cloud ice, 1.0 g/kg of snow and 11.7 g/kg of graupel,
part of it melting. It covers graupel with Khairoutdinov-Kogan rain
(`ihail = 0`, `irain = 0`). The hail storm has up to 13.7 g/kg of hail, also partly
melting, and rain rates up to 127 mm/h. Seifert-Beheng rain is tested on two real
warm cases: RICO, with up to 0.46 g/kg of rain, and SS11, with only 1e-4 g/kg.
Seifert-Beheng rain together with ice, and `eqtset = 1`, are tested
only with the synthetic columns, whose inputs come from
`tests/microphysics/tools/make_morrison_inputs.py` and whose answers come from the
original Fortran routine (`oracle/replay/replay_morrison.F`).

## Results (measured)

| Test | CPU single | CPU double | A100 single | A100 double |
|---|---|---|---|---|
| Scheme alone, 8 ice cases | identical | identical | identical | round-off |
| Scheme alone, RICO, 4 steps | identical | identical | identical | round-off |
| Scheme alone, supercell, 4 steps | identical | identical | identical | round-off |
| Scheme alone, supercell with hail, 4 steps | identical | identical | identical | round-off |
| Scheme alone, RICO with `irain = 1`, 3 steps | identical | identical | identical | round-off |
| Scheme alone, SS11, 2 steps | identical | identical | identical | round-off |
| Whole step, supercell with hail, 4 steps | 56 of 56 fields identical | 56 of 56 | 56 of 56 | round-off |
| Whole step, RICO with `irain = 1`, 3 steps | 42 of 42 fields identical | 42 of 42 | 42 of 42 | round-off |
| Whole step, supercell, 4 steps | 56 of 56 fields identical | 56 of 56 | 56 of 56 | round-off |
| Whole step, BOMEX, 3 steps | 42 of 42 fields identical | 42 of 42 | 42 of 42 | round-off |
| Whole step, RICO, 3 steps | 42 of 42 fields identical (64 ranks) | 42 of 42 (16 ranks) | not run (no one-rank dump) | not run |

"Identical" means the same bits at every owned point. Round-off on
the GPU in double: the root-mean-square error of every prognostic field is
at most 1.1e-12 of the rms change that the scheme makes (below 1e-13 on RICO with `irain = 0`), and
the largest difference in the whole step is 1e-12 of the field's maximum. The
cause was that the GPU's own `exp`, `log` and `pow` round differently. Since 20 Dec the port has glibc's
algorithms in double precision too, and the bits are equal ([report 12](12_audit.md)). In single precision it
always carried them (`cm1k_libm.hpp`). Compared with glibc 2.38 over
all 2^32 floats, `exp` differs for 2 values and `log` for none; `pow` differs for
5 of 4.9e9 pairs; all in the last bit.

In the supercell the dynamics stages and the end of the step were compared as
well: 220 of 220 comparisons are identical in single and double precision on CPU
and in single precision on the A100. The same holds for the supercell with hail
(348 of 348) and RICO with `irain = 1` (319 of 319); the validator compares more
fields since the turbulence was added.

The whole step of SS11 was compared later ([report 14](14_ss11.md)). SS11 has two rain totals because its domain moves. The second was ported
later and is checked on RICO with a moving grid ([report 12](12_audit.md)).

**Verdict: pass** for warm clouds with both rain options, and for ice with
graupel or hail and Khairoutdinov-Kogan rain. Seifert-Beheng rain together with
ice: pass on synthetic columns only.

There is no figure: the single-precision differences are zero everywhere.

Speed of `MP_GRAUPEL` on one A100 (measured, pool node, best of 5):

| Columns | Precision | Million points/s |
|---|---|---|
| raining RICO, 512 x 512 x 100 | single | 354 |
| supercell, 480 x 480 x 40 | single | 248 |
| same | double | 219 |
| supercell with hail, 480 x 480 x 40 | single | 215 |
| same | double | 192 |
| RICO with `irain = 1`, 512 x 512 x 100 | single | 335 |
| same | double | 213 |
| ice everywhere (hail_sb), 480 x 320 x 64 | single | 174 |
| same | double | 123 |

The dynamics ran at 101 million points/s on the same node, so warm
microphysics adds about 30% to the cost of the dynamics per point (calculated).

## How it works on the GPU

One thread per column; loops over levels run inside it, as in the Fortran. The
scheme needs about 50 work reals per point, so columns are processed in blocks
with at most 1.5 GB of work space. 131,072 columns at once (2.7 GB) is 7%
faster on RICO; 32,768 is 26% slower. Results do not depend on the block size.

Tall columns cost more per point, because fewer of them fit in the work space
(measured, 448 x 448 x 500 synthetic ice columns, single): 108 million points/s
with the default 1.5 GB and 141 million with 5.9 GB.

A block of 114,688 such columns crashed with an illegal memory access. Its work
array has 2.9e9 elements. The cause is the 32-bit index of Kokkos device
views ([report 03](03_driver.md), "Arrays above 2^31 elements"). The block is now limited to
2^31 elements. Species arrays above that size work since report 03.

## Rain evaporation without cold pools (`do_subcloud_homog`)

`do_subcloud_homog = .true.` (`&param22`, off by default) gives every point below cloud base the horizontal mean of the rain evaporation
and of its cooling at its level (Boing et al. 2012), so that showers make no cold pools. Rain still evaporates where it falls, and each level keeps
its water and heat. Cloud base is the lowest level with 0.2% cloudy points, else the condensation level of the mean air near the surface.

Against cm1-ucla `a80574e`, single precision, CPU, DYCOMS RF02 (32 x 32 x 96, drizzle evaporating below cloud): every part of steps 1, 2 and 900 has the
same bits, and a run from the start has them at steps 2, 300, 600 and 900 on 4 ranks. With the option off, the same comparison fails at step 900 in theta,
pressure and vapour, so it does act there. Not compared: double precision, and the search for cloud base in cloudless fields, which takes theta and vapour
from before the clipping. `homog_vapour = 0` (`&cm1k`, not in the Fortran) spreads only the cooling and leaves the vapour where the rain evaporated, to tell the two apart. With the option every column goes through the full scheme, also the clear ones.

**Rounding.** The mean cooling of one step is 1e-5 to 1e-4 K, and the last digit of 290 K in single precision is 3e-5 K. All points of a level get the same
increment, so the error does not average out. One GPU step of RICO (41 km, 35 droplets per cm3, hour 24): level means of theta were off by -6 to +11 microkelvin, up to a
fifth of the cooling. `fix_homog_means = 1` (`&cm1k`) adds the means directly to theta, pressure and vapour, and leaves less than 1 microkelvin; it no longer has the Fortran's
bits. `homog_vapour = 0` always does so: otherwise dry points would not be cooled at all, because the driver passes over changes below 1e-4 K where the vapour is unchanged.

**On GPUs** (Frontier, job 6227253, single precision; RICO, 1024 x 1024 x 100 at 40 m, 35 droplets per cm3, 300 steps from a raining state at 24 h, 16 GPUs).
Switched off, the whole state has the checksum of main, with `fix_clip_water` 0 and 1. Switched on, 4 x 4 and 2 x 8 ranks give the same bits, for
`homog_vapour` 0 and 1. After one step the largest error of a level mean of theta is 0.6 microkelvin with `fix_homog_means = 1` and 11.6 without it, of a mean cooling of 23 to
39 microkelvin per step. So use `fix_homog_means = 1` in single precision unless the Fortran's bits are wanted. No measurable cost. Not tested: double precision on the GPU,
`eqtset = 1`, and Khairoutdinov-Kogan rain with the switch on.

## Not ported

`efall = 1` (stops the run with an error) and the scheme's own budget
diagnostics (`tcond`, `tevac`, ...). None changes the state in the BOMEX, RICO, SS11 and LBA set-ups.
Radar reflectivity and the fall speeds are written since 20 Dec ([report 06](06_io.md)). Both rain totals are in the
restart file.

## Notes on the Fortran

- The removal of small water amounts (`pdefqtest`) rescales a column with
  `rho*q`, without the layer depth. On a stretched grid this does not conserve
  the column's water exactly. The port does the same.
- In the melting layer, the limiter of rain divides by `-PRE`. agy warned that it could be zero;
  codex and agy later both found from the code that the branch is not reached then.

- **Reflectivity is too high aloft.** `calc_refl10cm` divides the intercept of the size distributions, which is already per
  volume, by the air density once more. So dBZ is too high by 10 log10(1/density): nothing near the ground, 4 dB where the
  density is 0.4 kg/m3. cm1k copies this, so that the output can be compared. Not yet reported to cm1-ucla.

## Ice together with `irain = 1` (20 Dec)

The LBA set-up uses both, and there was no reference for it. New Fortran runs of the supercell with `irain = 1`, graupel and
hail, single and double precision, 64 ranks: in each of the four, all 352 comparisons of single steps (225, 300, 600 and 900)
are identical, and so are the runs from cm1k's own initial state to step 900.

## Single precision warms cloudy air (25 Dec, `fix_mp_rounding`)

In single precision the end of the microphysics adds a little heat in every step, always with the same sign. The CM1 Fortran does the same. Two causes, both checked by codex and agy:

- **1/p00.** The code computes pi = (p * rp00)**(R/cp) with rp00 = 1/p00. In single precision rp00 is 2.5e-8 too small (relative), so theta = T/pi comes out 2.1e-6 K too large on average,
  at every pressure, in every step, at every point that the scheme changes. With p/p00 the mean error is below 6e-8 K. The saturation adjustment of `ptype = 6` has the same line.
- **Small changes to a full temperature.** The last digit of 290 K is 3e-5 K. A change below 1.5e-5 K per step is lost, while the vapour keeps its part. Drizzle and light rain then moisten the
  air below cloud without cooling it. Slow condensation would lose its warming in the same way. Shorter steps lose more.

DYCOMS-II RF02, 128 x 128 x 96, 50 m x 5 m, 100 droplets per cm3, 2 h, one run each. The residual is the heat of the column (K kg/m2) that surface fluxes, radiation, rain and subsidence do not
explain; its value in double precision is an offset of the bookkeeping, only differences count.

| Run | Steps | Residual | Cooling by drizzle below 200 m |
|---|---|---|---|
| double | 2600 | 17.1 | 6.2 |
| single | 2535 | 23.6 | 4.9 |
| single, p/p00 only | 2540 | 19.4 | 5.5 |
| single, `fix_mp_rounding = 1` | 2577 | 17.3 | |
| single, quarter steps | 9973 | 42.5 | 0.6 |
| single, quarter steps, p/p00 only | 10017 | 28.4 | 1.7 |
| single, quarter steps, `fix_mp_rounding = 1` | 10014 | 17.4 | |
| Fortran, double (shipped physics) | 3600 | 34.9 | |
| Fortran, single | 3600 | 44.5 | |
| Fortran, single, half steps | 7200 | 51.0 | |

So 2.6e-3 K kg/m2 per step, about 2.7e-6 K per step over the 800 m below the inversion, in cm1k and in the Fortran. Nothing above the inversion, and no drift of the water. With `ptype = 6` (cloud, no
drizzle) it is 1.1e-3 per step, all from 1/p00, and the option removes it. Radiation and surface fluxes make no difference to it.

`fix_mp_rounding = 1` (`&cm1k`, default 0, `ptype = 5` or 6, not with `do_subcloud_homog`) keeps what is rounded off the temperature through the scheme and computes pressure, pi and theta at the end in
double precision; they are stored in single. No measurable cost (0.072 against 0.073 s per step). Off: the same output file, byte for byte, as before.

**RICO at 40 m** (128 x 128 x 100, `cfl_sum = 1.25`, 30 000 steps a day, first 20 h, little rain yet). Single minus double precision, heat made by the microphysics, K per day; one run each:

| | Mean, 0 to 2500 m | 600 to 1500 m | Below 600 m |
|---|---|---|---|
| `irain = 0` | +0.006 | +0.013 | +0.002 |
| `irain = 0`, half steps | +0.010 | +0.017 | +0.003 |
| `irain = 1` | +0.010 | +0.015 | +0.007 |
| `irain = 0`, `fix_mp_rounding` | -0.002 | -0.002 | 0.000 |
| `irain = 1`, `fix_mp_rounding` | -0.001 | -0.001 | 0.000 |

Small against the 2 K per day of the forcing, because few points are cloudy. Over 100 000 steps: 0.02 to 0.03 K in RICO, but 0.27 K below the inversion in RF02, where every column has cloud. A point that
is cloudy all the time gains 0.21 K from 1/p00 alone. Not tested: the rainy, organized stage of RICO, and ice.

Scripts and runs: `F/entrain/drift` on Frontier (jobs 6230282, 6230336, 6230389, 6230415).

## Open problems and follow-ups

- The work space of 1.5 GB is held for the whole run. Clear columns are skipped since report 11.
- Clipping makes water: 1.4% of the evaporated water in 24 h of shallow cumulus, a quarter to a third of the surface rain. It comes from columns whose total
  cloud water is negative, not from the stretched grid ([report 06](06_io.md), "How well the model conserves").

## Where the files are

`W = /pscratch/sd/m/mahf708/cm1port`, all under `W/micro`: builds
(`mkcpu.sh`, `mkgpu.sh`), synthetic cases `synth_{sp,dp}`, logs `log2_*`,
reviews `t/codex.out`, `t/agy3.out`. Fortran dumps: `W/runs/routine`. CPU task
`80-micro-validate-b.sh` (job 63493515); GPU pool tasks `75-cm1k-morrison-a` to
`-e`. Supercell: dumps in `W/runs/cloudy_ref/supercell_{sp,dp}`, logs `log3_*`, GPU
pool task `75-cm1k-morrison-ice`. Hail, RICO with `irain = 1` and SS11: dumps in
`W/runs/cloudy_ref/{supercell_hail,rico_irain1,ss11}_{sp,dp}`, logs `log4_*`, CPU
pool task `80-micro-hail-sb`, GPU pool task `75-cm1k-morrison-hail-sb`.
