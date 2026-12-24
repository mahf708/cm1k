# 19. DYCOMS-II RF01 and RF02 (testcase 4 and 5)

Nocturnal stratocumulus off California: RF01 without drizzle ([Stevens et al. 2005](https://pure.mpg.de/pubman/item/item_994900_5/component/file_994899/MWR_133-1443.pdf)),
RF02 with it ([Ackerman et al. 2009](https://pure.mpg.de/pubman/item/item_993972_7/component/file_1626192/2008MWR2582.pdf)). The Fortran has both; its namelists are
`les_StratoCuNoPrecip` (96 x 96 x 225, 35 m x 5 m) and `les_StratoCuDrizzle` (128 x 128 x 96, 50 m x 5 m at cloud top), 6 h each. cm1k takes them unchanged; the full six hours have not run yet.

## What was added

- `radiation/cm1k_simplerad`: longwave flux from the liquid water of the column.
- `microphysics/cm1k_satadj`: `ptype = 6`, saturation adjustment without rain. A fall speed (`v_t` other than 0) is refused.
- Morrison for `testcase = 5`: droplets fall as a lognormal spectrum (sigma 1.5, 55 per cm3); pressure and theta with the gas constants of the case.
- `isnd = 15`, `iwnd = 6` and `10`, `lspgrad = 1`. `icor = 0` now also switches the geostrophic forcing off, as in param.F, for every case.
- Output: `frad`, `thrad`, `zir`, `zirvar`; `ql` for `ptype = 6`.

## Same bits as the Fortran

Against `a80574e`, 32 x 32 columns with the levels of the case, tolerance 0 (`oracle/run/dycoms_ref.sh`, `cm1k_validate`), on a CPU:

| Compared | RF01 | RF02 |
|---|---|---|
| First state, columns of the base state (SP, DP) | identical | identical |
| Steps 1 and 2 stage by stage, steps 5 (DP), 10 (DP) and 20 (SP, DP; DP on 2 ranks) | identical | identical |
| Step 900, SP, 2 ranks (15 and 30 minutes; w up to 1.6 and 1.8 m/s, rain in RF02) | identical | identical |

On Frontier's GPUs (job 6225229, against the Fortran at `1915afa`, which needs `fix_clip_water = 0`), both cases, SP and DP:

- First state, steps 1, 2 and 1800 stage by stage, whole runs to steps 20, 900 and 1800 on 1 and 4 GPUs: identical. 1800 steps are 30 minutes of RF01 and 60 of RF02.
- Shipped grids, adaptive step, SP: 200 steps give one checksum on 1 and 8 GPUs, and with a restart after 100 steps from 1 to 1, 1 to 8 and 8 to 1 GPUs.
- 49 of 49 unit tests in each precision, on `dda407e`. The fixes after the review (`929f578`) have run on a CPU so far; `tests/init/dycoms_tests.cpp` holds the known bits of twelve steps of both cases.
- Speed: 0.10 s per step for RF01 and 0.08 for RF02 on one GPU.

The output files agree too, apart from: `frad` is written at w levels (the Fortran puts the first nz values on scalar levels); `thrad` has the density that the model
uses, 1.12 kg/m3 (the Fortran's output takes the density of the level); the snapshot `lwp` holds the cloud water with `ptype = 6` (0 in the Fortran);
`rain` and `prate` are missing with `ptype = 6` (0 in the Fortran).

## Where the Fortran's set-up departs from the papers

Not changed in cm1k. Found by us, codex and agy.

| Item | Fortran | Paper | Size |
|---|---|---|---|
| RF01 Coriolis parameter | 3.76e-5 1/s, the value of BOMEX (15 N) | not given in the text; RF02, same region, has 31.5 N, 7.6e-5 | run queued |
| RF01 total water below the inversion | 9.0 g/kg used as a mixing ratio; the 1.5 g/kg above is converted from a specific humidity | "total-water specific humidity" for both | 57 against 66 g/m2 of cloud water at the start (computed) |
| RF01 damping layer | from 1000 m | the 2005 models had sponges of 250 m or less where stated | not tested |
| RF01 surface stress | fixed u* = 0.25 m/s | drag coefficient 0.0011, which gives 0.30 m/s at 9 m/s | not tested |
| Heating rate | flux divergence over 1.12 kg/m3, added to theta without the Exner function | 1.13 kg/m3, meant for Boussinesq models | cooling 1.7% too weak at cloud top, where the two nearly cancel (computed from the first state) |

The Fortran also reads outside its column when no level, or the top level, holds more than 8 g/kg of water. cm1k then puts the inversion at 0 or at the lid.

## Six-hour runs

Queued on Frontier, three seeds for the main ones: both cases as shipped; RF01 with 7.62e-5 1/s and with the moister start; RF02 with Seifert-Beheng rain, without rain and
droplet fall (`ptype = 6`), and with 25 and 110 droplets per cm3. Also the Fortran in double precision over the full 6 h. No comparison with the papers' numbers before that.

## What stays open

- `budgets = 1`: the energy budget has a residual for these two cases, because their latent heat does not change with temperature (`lv2 = 0`) while the budget's formula assumes the usual constants. The water budget closes.
- `ptype = 6`: no `rain` field, and no fall speed.
