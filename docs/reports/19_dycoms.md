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

Six hours in double precision with the adaptive step (job 6225226): RF02 has the same bits in all model fields at the seven hourly outputs and in all shared statistics at 361 times; RF01 to 2.9 h, where the Fortran
run reached its time limit.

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
  58 observed, rain enough, and then entrainment is too weak (5.0). The bits are those of the Fortran, so it is CM1's; the cause is below.
- The largest variance of w is about 0.3 m2/s2, against 0.48 to 0.51 measured. The mean of the paper's models has the same gap.
- Without rain and droplet fall entrainment is 27% stronger and the water path 34 g/m2 lower. Same direction as the test of one model in the paper (6.7 mm/s without droplet fall, 5.0 with it). This run removes
  both processes, so it does not separate them.

The numbers of the papers were read from the PDFs by a tool, not checked by eye. Data and figure: `scripts/dycoms/`; runs: `/lustre/orion/cli115/proj-shared/mahf708/cm1k/dycoms/runs` (Frontier).

## Where RF02 loses its rain

Too little rain forms, about five times too little, and the depth of the cloud explains most of it. When our cloud is as deep as the observed one (360 m), in moister runs early on, 0.6 to 1.4 mm/day reach its base, against
1.29 observed. In each of these runs it then thins to 285 to 301 m, and the rain stays at 0.1 to 0.4. Why the real cloud was deeper at a mean water path no larger than ours is open. Evaporation is not the main cause.

![Rain against cloud depth](img/19_depth.png)

*Labels: change of the total water below the inversion against the case, g/kg. `rain_fall = 2`, 3 seeds per mark. The moister starts are a sensitivity, not measured profiles.*

We found no error in the rain scheme that explains it.
One possible reason is the case itself: the flight crossed heavily raining open cells and lightly raining closed ones, and the initial temperature and moisture are their average. Ackerman et al. (2009) say so, and expect a
mismatch even from a perfect model; more than half of their models have much less rain at cloud base than measured. Droplet number does not support this explanation: it was 54 to 56 per cm3 in the open cells and 60 to 80 in
the closed ones (their Table 1), and the case already uses the open-cell value. What remains is moisture. The papers we could read call the open cells colder and moister below cloud but give no numbers and no separate
soundings, so the two populations cannot be set up as two cases.

What was checked:

- **Fall speed of drizzle:** too fast in Morrison, but not the cause. With accurate speeds (`rain_fall = 2`) the evaporated share becomes the observed one and the surface rain two to three times larger; the flux in the cloud
  goes from 0.25 to 0.28 mm/day with the shipped rates. The published speeds (`rain_fall = 1`) give more largely because they are too slow.
- **Collection (accretion):** right. On our own fields full drop spectra collect 0.30 to 0.34 mm/day where Khairoutdinov-Kogan has 0.25, and 0.15 to 0.16 where Seifert-Beheng has 0.15.
- **New drizzle (autoconversion):** not short for the spectra measured. Full spectra on our fields give 0.02, 0.19, 0.33 and 0.50 mm/day for relative dispersions of the droplet radius of 0.15, 0.25, 0.30 and 0.35; the schemes give
  0.12 and 0.09. Ackerman et al. put the droplet spectra of RF02 at a geometric standard deviation near 1.2, which is a dispersion of 0.18 (the case prescribes 1.5, 0.42, for the droplets' fall).
- **A too even cloud:** no. The water path has a standard deviation of 51 g/m2 and the depth of 80 m, the same in boxes of 6.4, 12.8 and 25.6 km. But deep columns do not last: following the wind, the water path
  forgets itself (1/e) in 3 to 4 minutes at scales below 1 km, 11 to 15 at 1 to 3 km, and 40 or more above (minute output). A column model whose depth fluctuates matches our rain with 5 to 10.
- **Grid, domain, advection, sub-grid mixing:** see the table.

| `rain_fall = 2`, 3 seeds, hours 2 to 6 | Water path (g/m2) | Depth (m) | Largest flux: KK / SB | Surface: KK / SB | Entrainment (mm/s) |
|---|---|---|---|---|---|
| As coded | 108 / 107 | 300 / 301 | 0.29 / 0.21 | 0.08 / 0.09 | 6.7 / 6.8 |
| Autoconversion x 2 | 100 / 91 | 286 / 277 | 0.51 / 0.59 | 0.14 / 0.26 | 6.7 / 6.5 |
| Autoconversion x 4 | 91 / 70 | 271 / 241 | 0.84 / 0.92 | 0.25 / 0.42 | 6.4 / 6.1 |
| 80 droplets per cm3 (closed cells) | 106 / 108 | 301 / 303 | 0.12 / 0.02 | 0.03 / 0.005 | 7.3 / 7.3 |
| Total water -0.2 g/kg | 100 / 102 | 290 / 293 | 0.19 / 0.08 | 0.04 / 0.03 | 6.3 / 6.3 |
| +0.2 | 107 / 104 | 299 / 294 | 0.34 / 0.38 | 0.10 / 0.18 | 7.3 / 7.2 |
| +0.4 | 106 / 95 | 301 / 285 | 0.41 / 0.39 | 0.14 / 0.20 | 7.7 / 7.8 |

KK: Khairoutdinov-Kogan, SB: Seifert-Beheng. A moister start is forgotten: stronger entrainment and rain bring the water path back within two hours. In hours 0.5 to 2 the deep clouds (349 to 373 m) hold 141 to 162 g/m2, well
above the observed 100 ± 20; an observed cloud of that depth with so little water must be diluted or broken in places. Those hours include the spin-up.

No set-up tested here matches rain at cloud base, rain at the surface and entrainment together.

**Budget** (hours 2 to 6, 3 seeds, mm/day; rates summed inside Morrison in a private build that keeps the bits; closes to 0.2%)

| | Khairoutdinov-Kogan (shipped, `irain = 0`) | Seifert-Beheng (`irain = 1`) | Observed |
|---|---|---|---|
| Autoconversion | 0.123 | 0.058 | |
| Accretion | 0.125 | 0.064 | |
| Evaporation in and below cloud | 0.219 | 0.089 | |
| Largest rain flux | 0.248, at 620 m | 0.127, at 579 m | 1.29 ± 0.14, cloud base |
| Surface | 0.030 | 0.034 | 0.35 ± 0.11 |

All the rain that forms, 0.25, is less than what was observed to reach the ground, 0.35. Without evaporation below cloud the surface gets 0.24, and the flux in the cloud stays at 0.27.

**The fall speed.** Morrison uses 842 D^0.8 for rain of every size. Mean speeds over his exponential spectrum, m/s, against those of Beard (1976) over the same spectrum:

| Mean-volume diameter | Mass: Morrison / Beard / Khairoutdinov-Kogan | Number: Morrison / Beard |
|---|---|---|
| 50 µm | 0.56 / 0.31 / 0.10 | 0.18 / 0.04 |
| 100 µm | 0.98 / 0.80 / 0.40 | 0.31 / 0.13 |
| 200 µm | 1.71 / 1.77 / 1.00 | 0.53 / 0.35 |

Two options, both off by default: `rain_fall = 1` takes the speeds published with each rain scheme, `rain_fall = 2` Beard's. codex found no error in the rates, units, drop sizes or evaporation.

![Rain in RF02](img/19_rain.png)

*Each mark is the mean of three seeds. The best estimate of the fall speed is "Beard"; the two published laws are too slow for drizzle. "Half mixing": sub-grid mixing of heat and water halved; "WENO off": for scalars; "KK, both" and "SB, both": the two together; "both × 2": autoconversion and accretion doubled.*

| RF02, hours 2 to 6, 3 seeds | Water path (g/m2) | Largest rain flux | Surface rain | Evaporated | Entrainment (mm/s) |
|---|---|---|---|---|---|
| Observed | 100 ± 20 | 1.29 ± 0.14 | 0.35 ± 0.11 | 73% | 6.0 to 7.6 |
| Shipped | 110 | 0.25 | 0.030 | 88% | 6.8 |
| Autoconversion x 2 / accretion x 2 / both | 104 / 102 / 88 | 0.46 / 0.47 / 0.78 | 0.06 / 0.10 / 0.20 | 87 / 79 / 75% | 6.7 / 6.7 / 6.6 |
| WENO off / half mixing | 135 / 129 | 0.37 / 0.36 | 0.06 / 0.05 | 85 / 87% | 5.9 / 5.9 |
| dx = 25 m / domain x 2 | 105 / 108 | 0.25 / 0.24 | 0.03 / 0.03 | 88 / 89% | 6.8 / 6.8 |
| **`rain_fall = 2`, Khairoutdinov-Kogan** | 107 | 0.28 | 0.072 | 74% | 6.8 |
| only the number speed / only the mass speed | 108 / 108 | 0.22 / 0.33 | 0.060 / 0.027 | 72 / 92% | 6.8 / 6.8 |
| + half mixing | 127 | 0.43 | 0.13 | 71% | 5.8 |
| **`rain_fall = 2`, Seifert-Beheng** | 109 | 0.23 | 0.094 | 58% | 6.7 |
| only the number speed / only the mass speed | 111 / 107 | 0.10 / 0.28 | 0.046 / 0.070 | 56 / 75% | 6.8 / 6.8 |
| + half mixing | 124 | 0.41 | 0.18 | 56% | 5.9 |
| `rain_fall = 1`, Khairoutdinov-Kogan | 105 | 0.64 | 0.033 | 95% | 6.7 |
| + WENO off / half mixing / both | 124 / 119 / 135 | 0.98 / 1.01 / 1.31 | 0.09 / 0.10 / 0.19 | 91 / 90 / 86% | 5.9 / 5.8 / 5.1 |
| `rain_fall = 1`, Seifert-Beheng | 99 | 0.34 | 0.20 | 40% | 6.7 |
| + WENO off / half mixing / both | 117 / 114 / 123 | 0.60 / 0.56 / 0.85 | 0.39 / 0.34 / 0.56 | 36 / 40 / 34% | 5.8 / 5.7 / 5.0 |

- A slower fall of mass lets drops collect more cloud water; a slower fall of number leaves fewer, larger drops, of which less evaporates. All leave entrainment as it was.
- `rain_fall = 1` raises the largest flux 2.5 times with either scheme, but its laws are up to three times slower than Beard's for drizzle, so this is not a better model. With Seifert-Beheng the drop number
  stays behind the mass: 40% of a column's drops gather in the upper 100 m of the cloud (22% as shipped; 32% with `rain_fall = 2`).
- Our cloud is 303 m deep (base 539 m, top 842 m), the observed one 360 m (top 800 m), at about the same water path. Drizzle at cloud base is often scaled as depth³/N. The observed flux divided by that is 0.16
  (mm/day per 10⁵ m³ cm³), the shipped run's 0.05, and with Beard's speeds 0.05 to 0.07. So the depth explains only a part: at equal depth the flux is still 2 to 3 times too small.
- Less mixing gives more rain through a thicker cloud, but lowers entrainment below the observed range.
- The numbers from full drop spectra come from a column model with collisions, fall, mixing and evaporation (project thread on the science of cm1k, not in this repository). With our spread of depths and a memory of 5 to 10 minutes it gives
  0.6 to 0.8 mm/day at cloud base for a dispersion of 0.25, still half of the observed flux.
- No effect beyond the seeds: 25 m columns, a doubled domain, and with `rain_fall = 1` domains up to 25.6 km (1 seed).
- 4th-order centred advection for everything is not usable here: a quarter to a third of the variance of w under the inversion is grid noise, and the water path falls to 39 g/m2.
- Observed rain is patchy: 6.6% of the path at 70 m had at least 1 mm/day and carried 85% of the rain. Shipped run: under 0.05%. With `rain_fall = 1`: 0.6 to 1.6% of the area with 18 to 38% (Khairoutdinov-Kogan),
  2.6 to 5.2% with 20 to 30% (Seifert-Beheng). With `rain_fall = 2`: at most 0.7% with 8%. Our rain is too even.
- The observed value at cloud base comes from a radar relation fitted to droplets and drizzle together. Droplet sedimentation, not counted above, is 0.04 mm/day at our cloud base but 0.77 at the height of the largest rain flux.

## Why RF01 entrains too fast

The largest effect found is the sub-grid mixing of heat and water at the inversion; the 5 m levels add a part, scalar WENO a small one. The radiation is not the cause. Finer columns do not slow it. Without that mixing entrainment falls from 5.4 to 4.7 mm/s, and to 4.1 with WENO off as well
(observed 3.9 ± 1). Means over hours 2 to 6, 3 seeds.

**With a stable time step** (`cfl_sum = 1.25`; runs in `F/entrain`). The shipped step passes the stability limit in diagonal wind and gives single-point spikes at the inversion in the first two hours, in the Fortran too.

| RF01, `cfl_sum = 1.25` | Water path (g/m2) | Entrainment (mm/s) | Cover |
|---|---|---|---|
| As shipped otherwise | 38 | 5.2 | 0.954 |
| WENO off for scalars | 59 | 5.0 | 0.994 |
| WENO off and half mixing | 65 | 4.7 | 0.995 |
| WENO off and no mixing above 200 m | 74 | 4.2 | 0.997 |

Without scalar WENO the advection makes false extremes at the inversion at any time step: cloud water above 1 g/kg just over it, and mean total water down to 0.94 g/kg in air that holds 1.5. So the runs with WENO off are not better
ones, although their water path is nearer the observations. The runs that keep WENO and only reduce the sub-grid mixing (below) are clean in hours 2 to 6 and show the same direction.

Two more checks with `cfl_sum = 1.25` (3 seeds, hours 2 to 6):

- Grid that moves with the wind (7, -5.5 m/s): 5.15 mm/s and 31 g/m2, against 5.19 and 38 on the fixed grid. The cloud blowing through the grid does not explain the fast entrainment. Mild spikes (at most 1.8 g/kg of cloud water) remain in the
  first two hours at any time step; their cause is unknown.
- A quarter of the time step, run only with Morrison microphysics at 100 droplets/cm3: 4.87 mm/s and 43.6 g/m2, against 4.89 and 44.2. The results no longer depend on the step there.

**Finer grids** (Morrison microphysics, 100 droplets/cm3, not the shipped RF01 set-up; `cfl_sum = 1.25`, hours 2 to 6; runs in `F/entrain`):

| Columns (RF01 / RF02) x levels (m) | RF01 entrainment (mm/s) | RF01 water path (g/m2) | RF02 entrainment (mm/s) | RF02 water path (g/m2) |
|---|---|---|---|---|
| 35 / 50 x 5 (shipped grids) | 4.89 | 44 | 7.45 | 100 |
| 5.83 / 6.25 x 5 | 5.06 | 34 | 7.72 | 67 |
| 35 / 50 x 1.25 | 4.44 | 57 | 6.47 | 125 |
| 5.83 / 6.25 x 1.25 (one seed) | 4.57 | 54 | 6.67 | 111 |

Finer levels slow entrainment in both cases, by about 0.5 (RF01) and 1.0 mm/s (RF02); finer columns do not. RF01 at 1.25 m is within the observed 3.9 ± 1. The results have not converged in the level spacing; 0.625 m levels are next.

**With the shipped time step** (job 6225954):

| RF01 | Water path (g/m2) | Entrainment (mm/s) | Largest variance of w (m2/s2) |
|---|---|---|---|
| Observed | about 60 | 3.9 ± 1 | |
| Shipped | 44 | 5.4 | 0.41 |
| Half sub-grid mixing of heat and water / none above 200 m | 49 / 57 | 5.1 / 4.7 | 0.45 / 0.51 |
| WENO off for scalars | 56 | 4.9 | 0.47 |
| WENO off and half mixing / none above 200 m | 62 / 70 | 4.6 / 4.1 | 0.48 / 0.51 |
| dz = 2.5 m / dx = 17.5 m / half time step | 48 / 41 / 38 | 5.1 / 5.3 / 5.2 | 0.46 / 0.40 / 0.38 |

- The net longwave flux jumps by 69 W/m2 across the cloud top, as the formula of the case gives for this water path (68).
- Not a cure for both cases: the changes that bring RF01 towards the observations take RF02, which was right, below its range (5.9 with either, 5.1 with both and `rain_fall = 1`).
- Centred advection also slows entrainment (3.3 to 4.0), but only because half of the cloud is gone.

Runs of these two sections (also jobs 6226681 and 6226989, private build with factors on the rates and the start): `/lustre/orion/cli115/proj-shared/mahf708/cm1k/dycoms/rain` and `rf01x`; figure: `scripts/dycoms/plot_rain.py`.

## What stays open

- `budgets = 1`: the energy budget has a residual for these two cases, because their latent heat does not change with temperature (`lv2 = 0`) while the budget's formula assumes the usual constants. The water budget closes.
- Why RF02's cloud stays 360 m deep in the observations and thins to 300 m here, with entrainment in the observed range. Open and closed cells as two cases would need their soundings from the flight data.
- `ptype = 6`: no `rain` field, and no fall speed.
