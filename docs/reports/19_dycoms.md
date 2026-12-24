# 19. DYCOMS-II RF01 and RF02 (testcase 4 and 5)

Nocturnal stratocumulus off California: RF01 without drizzle ([Stevens et al. 2005](https://pure.mpg.de/pubman/item/item_994900_5/component/file_994899/MWR_133-1443.pdf)),
RF02 with it ([Ackerman et al. 2009](https://pure.mpg.de/pubman/item/item_993972_7/component/file_1626192/2008MWR2582.pdf)). The Fortran has both; its namelists are
`les_StratoCuNoPrecip` (96 x 96 x 225, 35 m x 5 m) and `les_StratoCuDrizzle` (128 x 128 x 96, 50 m x 5 m at cloud top), 6 h each. cm1k takes them unchanged.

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
- 49 of 49 unit tests in each precision, on `dda407e`. After the review (`929f578`): 50 of 50 in each precision (job 6225278); `tests/init/dycoms_tests.cpp` holds the known bits of twelve steps of both cases.
- Speed: 0.10 s per step for RF01 and 0.08 for RF02 on one GPU.

The output files agree too, apart from: `frad` is written at w levels (the Fortran puts the first nz values on scalar levels); `thrad` has the density that the model
uses, 1.12 kg/m3 (the Fortran's output takes the density of the level); the snapshot `lwp` holds the cloud water with `ptype = 6` (0 in the Fortran);
`rain` and `prate` are missing with `ptype = 6` (0 in the Fortran).

## Where the Fortran's set-up departs from the papers

Not changed in cm1k. Found by us, codex and agy.

| Item | Fortran | Paper | Size |
|---|---|---|---|
| RF01 Coriolis parameter | 3.76e-5 1/s, the value of BOMEX (15 N) | not given in the text; RF02, same region, has 31.5 N, 7.6e-5 | no effect beyond the spread of the seeds |
| RF01 total water below the inversion | 9.0 g/kg used as a mixing ratio; the 1.5 g/kg above is converted from a specific humidity | "total-water specific humidity" for both | 57 against 66 g/m2 of cloud water at the start (computed); no effect beyond the spread of the seeds after 2 h |
| RF01 damping layer | from 1000 m | the 2005 models had sponges of 250 m or less where stated | not tested |
| RF01 surface stress | fixed u* = 0.25 m/s | drag coefficient 0.0011, which gives 0.30 m/s at 9 m/s | not tested |
| Heating rate | flux divergence over 1.12 kg/m3, added to theta without the Exner function | 1.13 kg/m3, meant for Boussinesq models | cooling 1.7% too weak at cloud top, where the two nearly cancel (computed from the first state) |

The Fortran also reads outside its column when no level, or the top level, holds more than 8 g/kg of water. cm1k then puts the inversion at 0 or at the lid.

## Six-hour runs

19 runs on Frontier (job 6225225, single precision, one GPU each, 6 to 13 minutes). Means over hours 2 to 6; in brackets the range of the seeds.

![Six-hour runs](img/19_dycoms.png)

*Lines: means of the seeds; shading: their range. Grey: observed. Look at the rain (lower right): the shipped RF02 is ten times below the observations.*

| Run | Seeds | Liquid water path (g/m2) | Entrainment (mm/s) | Surface rain (mm/day) |
|---|---|---|---|---|
| RF01 as shipped | 3 | 43.9 (43.1 to 45.5) | 5.4 | 0 |
| RF01, Coriolis 7.62e-5 | 3 | 44.6 (42.8 to 46.4) | 5.4 | 0 |
| RF01, 9.08 g/kg below the inversion | 3 | 45.1 (42.9 to 46.3) | 5.4 | 0 |
| RF02 as shipped | 3 | 110 (108 to 114) | 6.8 | 0.030 (0.027 to 0.034) |
| RF02, Seifert-Beheng rain | 3 | 110 (109 to 111) | 6.8 | 0.034 (0.030 to 0.037) |
| RF02, `ptype = 6`: no rain, no droplet fall | 2 | 76 (74 to 78) | 8.6 | 0 |
| RF02, 110 droplets per cm3 | 1 | 106 | 7.6 | 0.005 |
| RF02, 25 droplets per cm3 | 1 | 92 | 5.0 | 0.29 |

**RF01 against the literature**
- Entrainment is too strong: 5.4 mm/s against 3.9 ± 1 observed ([Stevens et al. 2003](https://pure.mpg.de/pubman/item/item_1587536_6/component/file_1653384/QJRMS-129-2003-3469.pdf)).
  Most models of the 2005 comparison were at least 20% too high as well, as Ackerman et al. (2009) recall.
- The water path in hours 2 to 4 (46 g/m2) lies in the range of those models (5 to 59, last hour of 4).
- Cloud covers 98 to 99.5% of the columns; observed more than 99%.

**RF02 against the literature**
- Water path 110 g/m2: observed about 100 ± 20. Entrainment 6.8 mm/s: observed 6.0 to 7.6 (both as quoted in [this study](https://cdn.knmi.nl/system/data_center_publications/files/000/067/925/original/2007jd008536.pdf)).
- **Surface rain is about ten times too weak:** 0.03 mm/day against 0.35 ± 0.11 ([radar, Table 1](https://pure.mpg.de/pubman/item/item_1587523_4/component/file_1587591/JAS-3355.pdf)). The models of the paper
  have a mean near the low end of the measured range and a median of about half that, so cm1k is low among them too. Both rain schemes give the same. Only 25 droplets per cm3, less than half of the
  58 observed, rain enough, and then entrainment is too weak (5.0). Cause not looked into; the bits are those of the Fortran, so it is CM1's.
- The largest variance of w is about 0.3 m2/s2, against 0.48 to 0.51 measured. The mean of the paper's models has the same gap.
- Without rain and droplet fall entrainment is 27% stronger and the water path 34 g/m2 lower. Same direction as the test of one model in the paper (6.7 mm/s without droplet fall, 5.0 with it). This run removes
  both processes, so it does not separate them.

The numbers of the papers were read from the PDFs by a tool, not checked by eye. Data and figure: `scripts/dycoms/`; runs: `/lustre/orion/cli115/proj-shared/mahf708/cm1k/dycoms/runs` (Frontier).

## What stays open

- `budgets = 1`: the energy budget has a residual for these two cases, because their latent heat does not change with temperature (`lv2 = 0`) while the budget's formula assumes the usual constants. The water budget closes.
- Why RF02 rains so little. The Fortran in double precision over the full 6 h with the adaptive step is still queued (job 6225226).
- `ptype = 6`: no `rain` field, and no fall speed.
