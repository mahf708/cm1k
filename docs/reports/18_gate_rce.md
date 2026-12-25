# The GATE giga-LES and radiative-convective equilibrium (24 Dec 2026)

Two cases of deep convection from the E3SM library ([scmlib](https://github.com/E3SM-Project/scmlib)), without a Fortran reference: the tests are the
papers. GATE is the idealized mean of GATE Phase III of Khairoutdinov et al. (2009, [10.3894/JAMES.2009.1.15](https://doi.org/10.3894/JAMES.2009.1.15)).
RCE is `RCE_small` of RCEMIP (Wing et al. 2018, [10.5194/gmd-11-793-2018](https://doi.org/10.5194/gmd-11-793-2018)).

`python3 scripts/gate_rce/make_case.py gate|rce DIR` writes all input files. Both use `testcase = 0` and the input files of [MAGPIE.md](../MAGPIE.md); neither has a testcase number of its own.

## The GATE forcing already holds the radiation

`divT` in `GATEIDEAL_iopfile_4scam.nc` is the advective **plus** the radiative cooling of the paper's Fig. 1a. At 5.2 km the figure gives -4.00 and -1.54 K/day,
the file -5.55; at 46 m the figure -2.58, the file -2.62. The two agree within about 0.05 K/day at most levels at which both curves could be read, and within 0.14 near 470 and 660 m.
So cm1k runs the case with `radopt = 0`. A model that also computes longwave cooling counts it twice.

| Budget of the file, whole column | |
|---|---|
| cooling | 403 W/m2, as much as 13.9 mm/day of rain |
| moistening | 288 W/m2, or 9.96 mm/day |

In a steady state the rain is therefore near evaporation plus 10 mm/day.

## Set-up

| | GATE | RCE |
|---|---|---|
| Domain, levels | 204.8 km; the paper's 256 levels (50 m below 1.2 km, 100 m from 5 to 18 km, 300 m at 26.9 km) or its 64 | 96 km, 1 km; the 74 levels of RCEMIP to 33 km |
| Start | the file; above its top (17.3 km) a tropical standard atmosphere | the analytic profile for 295, 300 or 305 K |
| Forcing | `divT`, `divq`, steady; mean wind nudged over 2 h; no subsidence, no Coriolis force | RRTMG every 300 s, sun fixed at 42.05 degrees and 551.58 W/m2 |
| Sea | 299.88 K | 295, 300 or 305 K, albedo 0.07 |
| Damping | above 19 km, to the domain mean, rate up to 1/(2 min) | above 25 km, to the domain mean |

Choices that the sources leave open or that differ from them:

- GATE: the file has 105% relative humidity at 959 hPa. The script cuts the start at 99%, which takes out up to 0.90 g/kg (`--cap-rh 9` keeps it).
- GATE: above 14 km the start is supersaturated over ice by up to 65%, so thin ice forms in the first hours. The paper's Fig. 10 has the same wedge, so this stays.
- Microphysics (Morrison, two moments) and sub-grid mixing (TKE) are cm1k's, not SAM's.
- RCE: the emissivity of the sea is that of CM1, 0.98; not compared with what other RCEMIP models take.

New options of cm1k, all off by default: `maps_frq` (2-d fields at an interval of their own; same bits with and without), `rad_fixed_sza` with `rad_sza_deg` and `rad_fixed_solcon` (as in cm1-ucla `a80574e`), `rad_rcemip_ozone`, `rad_no_cfc`, `sfc_min_wind` ([STATE.md](../STATE.md)).

## Does cm1k apply what the files say?

32 x 32 x 64 points at 1.6 km, minutes 5 to 40, before there is convection (CPU, single precision). Tendencies of the domain mean, per day:

| Height | T, model | T, forcing | water, model | water, forcing |
|---|---|---|---|---|
| 1198 m | -3.59 K | -3.61 | 2.13 g/kg | 2.14 |
| 2021 m | -4.67 | -4.73 | 2.08 | 2.12 |
| 4758 m | -5.33 | -5.57 | 1.20 | 1.29 |
| 9258 m | -3.02 | -3.26 | 0.30 | 0.34 |

The difference grows upward because the cooling column contracts and the air above it sinks (the stratosphere warms by up to 1.7 K/day at fixed height, with no forcing there).
The mean wind stays within 0.02 m/s of its target above the lowest 100 m.

RCE: the sun at the top is 409.58 W/m2 (RCEMIP: 409.6), and the sea reflects 7.0% of what reaches it.

## GATE at 1600 to 100 m

![Rain, CAPE and cloud cover](img/18_gate.png)

*Left, middle: runs on the full 204.8 km domain beside Fig. 3 of the paper (rain: means of the hour before; the paper's curves were read off the figure). The burst of rain appears at 400 m and finer; 1600 m is not drawn.
Right: the same 400 m clouds have a cover between 18 and 100%, depending on what counts as cloudy.*

Frontier, single precision, 24 h, code `00e9c51` (100 m: `34fb02b`). Means of hours 12 to 24; cover: columns with a point of cloud water plus ice above 1e-5 kg/kg.

| Run | Rain, mm/day | Latent heat, W/m2 | Sensible heat | CAPE, J/kg | Cover, % | Cloud water, g/m2 | Ice, snow, graupel |
|---|---|---|---|---|---|---|---|
| Paper, SAM 100 m (Fig. 3) | 12.2 | 56 | 8.9 | 1500 | 26 | | |
| 1600 m | 13.2 | 55 | 10.3 | 1424 | 48 | 61 | 209 |
| 1600 m, 64 levels | 13.5 | 57 | 10.4 | 1394 | 39 | 49 | 258 |
| 800 m | 13.2 | 56 | 10.4 | 1398 | 52 | 59 | 218 |
| 800 m, start not cut at 99% humidity | 13.3 | 56 | 10.3 | 1384 | 50 | 56 | 221 |
| 800 m, other amplitude of the first noise | 12.9 | 56 | 10.3 | 1368 | 48 | 59 | 203 |
| 400 m | 11.7 | 57 | 10.0 | 1362 | 48 | 54 | 179 |
| 200 m | 13.1 | 59 | 10.1 | 1327 | 46 | 55 | 217 |
| **100 m** | **12.4** | **58** | **9.8** | **1352** | **50** | **54** | **196** |

- At the paper's own grid of 100 m the rain (12.4 against 12.2 mm/day) and the latent heat (58 against 56 W/m2) agree with it. The budget nearly forces the rain, so its mean is a weak test: single hours differ by several mm/day.
- CAPE is 5 to 12% lower than in SAM, 10% at 100 m, and the sensible heat 10 to 17% higher. Not explained; schemes for microphysics, mixing and surface all differ.
- No quantity changes steadily with the grid from 800 to 100 m: rain 13.2, 11.7, 13.1, 12.4 mm/day, CAPE 1398, 1362, 1327, 1352 J/kg. The three 800 m runs, which differ only in the start, already spread by 0.4 mm/day and 30 J/kg. One run per grid cannot say more.
- The first deep convection depends on the grid. The coarser runs have no burst of rain, the finer ones do, and it comes later and closer to the paper's at 100 m:

| | Highest CAPE, J/kg | at hour | Highest rain in 5 minutes, mm/day | at hour |
|---|---|---|---|---|
| Paper | 1965 | 5.75 | 25.9 (half-hourly points) | 7.25 |
| 800 m | 1590 | 5.0 | no early burst | |
| 400 m | 1587 | 4.3 | 24.3 | 5.7 |
| 200 m | 1597 | 4.4 | 23.6 | 5.4 |
| 100 m | 1628 | 4.7 | 24.6 | 6.25 |

  At 100 m the burst is still an hour early, and CAPE has built up less by then. The first noise, the moisture cut at 99% and the mixing scheme could each do that; none has been tested at this grid.

**Cloud cover.** The paper gives no definition. At 100 m an optical depth above 3 gives 27%, above 1 39%, above 0.3 68%; a path above 20 g/m2 30%, above 50 g/m2 19%; the hourly values differ by several percent. 400 m is the same within 5%: there (hours 12 to 24) an optical depth above 3 gives 26%, above 1 39%, above 0.1 100%; a path above 20 g/m2 29%. At 10 to 12 km
83 to 92% of the domain has more than 1e-6 kg/kg of cloud, but only 4 to 14% more than 1e-5. So the difference in the table can be one of definition, and the comparison decides nothing. (Optical depth: drops from 100 per cm3, ice crystals of 30 um, both assumed.)

**Updrafts.** Cloudy points that rise faster than 1 m/s, hours 12 to 24, mean w in m/s and water (vapour, cloud water, ice) above the mean of the level in g/kg:

| Height, km | w: 800 m | 400 m | 200 m | 100 m | water: 800 m | 400 m | 200 m | 100 m | area at 100 m, % |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 1.90 | 2.07 | 2.11 | 2.10 | 2.16 | 2.11 | 2.07 | 2.01 | 0.88 |
| 3 | 2.69 | 2.90 | 3.10 | 3.11 | 2.03 | 2.06 | 2.15 | 2.12 | 0.86 |
| 5 | 3.64 | 3.66 | 3.86 | 3.68 | 1.72 | 1.74 | 1.78 | 1.69 | 0.69 |
| 8 | 3.15 | 2.91 | 3.09 | 2.93 | 0.79 | 0.77 | 0.82 | 0.77 | 0.56 |
| 10 | 2.81 | 2.66 | 2.75 | 2.50 | 0.23 | 0.23 | 0.24 | 0.21 | 0.50 |

Below 4 km the cores speed up from 800 to 200 m and not further at 100 m. Higher up there is no order.

A film and a map of the 100 m run are on [Clouds from cm1k](https://claude.ai/artifact/59b8pakAS7uJinWFiBq38S).

**Water and mass.** The change of vapour and condensate plus rain minus evaporation is 9.93 to 9.96 mm in 24 h in all runs; the forcing puts in 9.96. The surface pressure falls by 0.1 hPa
in 24 h, so the drift that a closed lid causes in the flowers case does not matter here.

**Restart.** At 200 m and at 100 m, 500 steps repeated from the restart file of hour 21 have the checksums of the straight run (64 and 256 AMD GPUs).

**Cost.** At 100 m (2048 x 2048 x 256) 0.147 s per step on 256 GPUs, 24,074 steps: 37.5 node-hours in two jobs with output and the restart test, and 2.7 TB of files. At 200 m 0.124 s per step on 64 GPUs, 21,302 steps, 47 minutes with output: 6.3 node-hours. At 400 m 0.114 s per step on 16 GPUs with a mean step of 4.6 s: 1.2 node-hours for the 24 h.

## GATE with the longwave counted twice

RRTMG's longwave on top of the full forcing, sun off, 1600 m, means of hours 12 to 24 (job 6226975, one run each):

| Run | Rain, mm/day | Latent heat, W/m2 | CAPE, J/kg | Cover, % | Cloud water, g/m2 | Ice, snow, graupel | Vapour at 24 h, mm |
|---|---|---|---|---|---|---|---|
| forcing only | 13.2 | 55 | 1424 | 48 | 61 | 209 | 50.9 |
| with longwave | 16.5 | 64 | 1391 | 64 | 73 | 270 | 48.1 |
| 64 levels, forcing only | 13.5 | 57 | 1394 | 39 | 49 | 258 | 50.6 |
| 64 levels, with longwave | 16.0 | 65 | 1315 | 49 | 61 | 302 | 48.4 |

The second cooling adds 2.5 to 3.3 mm/day of rain (19 to 25%) and dries the column by about 2.5 mm in a day. Without it the rain is 8 to 11% above the paper's 12.2 mm/day, with it 31 to 35%.

## BOMEX: the height of the radiative cooling

CM1's BOMEX lets the cooling of 2 K/day end at 2100 m, the published case at 3000 m ([report 08](08_bomex_rico.md)). Eight runs with each, hours 3 to 6, mean and standard deviation over the runs (Frontier job 6226975):

| | to 2100 m (CM1) | to 3000 m (`fix_bomex_cooling = 1`) |
|---|---|---|
| Cloud cover, % | 9.3 ± 0.5 | 9.3 ± 0.4 |
| Liquid water path, g/m2 | 6.34 ± 0.43 | 6.38 ± 0.35 |
| Largest cloud fraction, % | 5.59 ± 0.20 | 5.56 ± 0.22 |
| Cloud top, m | 1800 ± 19 | 1812 ± 18 |
| Inversion, m | 1781 ± 11 | 1788 ± 14 |

No difference is larger than the noise. The option stays off.

## RCE: 100 days at 295, 300 and 305 K

96 x 96 columns at 1 km, 74 levels, one run per temperature. The rain is steady from about day 40. Means of days 60 to 100 (radiation: to day 99.5):

| | 295 K | 300 K | 305 K | RCEMIP at 300 K: CM1 | 17 model versions: median (range) |
|---|---|---|---|---|---|
| Rain, mm/day | 2.29 | 2.80 | 3.47 | 2.8 | 2.9 (1.6 to 4.8) |
| Latent heat, W/m2 | 64.0 | 77.7 | 95.4 | 75.1 | 79 (47 to 103) |
| Sensible heat, W/m2 | 9.3 | 8.6 | 7.4 | 7.9 | 9.7 (4.5 to 35) |
| Radiative cooling of the air, W/m2 | 73.0 | 87.2 | 105.2 | 88.5 | 89 (52 to 122) |
| Outgoing longwave, W/m2 | 239.5 | 244.9 | 251.5 | 243.0 | 253 (225 to 263) |
| Water vapour, mm | 26.8 | 40.6 | 61.6 | 42.6 | 38 (29 to 48) |
| Ice, snow, graupel, g/m2 | 106 | 94 | 86 | 94 | 43 (3 to 94) |
| Cloud water, g/m2 | 13.7 | 14.0 | 14.2 | | |
| CAPE, J/kg | 1183 | 2336 | 4118 | | |

The last two columns are the small-domain runs at 1 km in Wing et al. (2020, [10.1029/2020MS002138](https://doi.org/10.1029/2020MS002138)), appendix table; the median is ours, over the models with resolved convection. Their liquid water path is left out, because it may include rain.

- At 300 K cm1k is close to CM1 (release 19.6) in every row: 4% or less apart in rain, latent heat, cooling and longwave, 5% in vapour, 9% in sensible heat. It shares CM1's place at the top of the range in ice.
- From 295 to 305 K rain grows by 4% per degree and vapour by 9% per degree. High cloud moves up, its peak from near 10 to near 12 km.
- In the steady state it rains 0.03, 0.04 and 0.07 mm/day more than evaporates (1.2, 1.6 and 2.0%). The model makes this water, and so does CM1: next section.

Cost: 16 days per hour of wall time on 2 GPUs, 0.03 s per step of 12 s.

## The model makes water: 1 to 2% of the rain

**CM1 does the same.** A 4 h storm on 48 x 48 columns (1 km, the RCE levels, the sounding of Weisman and Klemp (1982) with shear, no surface fluxes, so water can only leave as rain), single precision, on the CPU:

| Hour | Water in the air, mm | Rain, mm | Water made, mm | of which by clipping negative values |
|---|---|---|---|---|
| 0 | 45.220 | 0 | 0 | 0 |
| 1 | 45.119 | 0.121 | 0.021 | 0.0002 |
| 2 | 43.529 | 1.750 | 0.059 | 0.0005 |
| 4 | 41.296 | 3.998 | 0.074 (1.9% of the rain) | 0.0008 |

These are the Fortran's numbers (f18f4d5). cm1k has the same bits after all 2400 steps, in temperature, pressure, wind, vapour and every kind of condensate (`fix_clip_water = 0`).

**Cause: the way vapour is advected.** CM1 advances the mixing ratio q, with the base-state density rho0: `dq/dt = -(1/rho0) [div(rho0 u q) - q div(rho0 u)]`. That keeps the sum of rho0 q, not of rho q. The true density comes afterwards from pressure, temperature and vapour,
and does not follow the mass flux exactly. Both terms were computed inside the model, in RCE runs continued from day 100 (10 to 12 h):

| mm/day | 295 K | 300 K | 305 K |
|---|---|---|---|
| Water made, measured | 0.032 | 0.045 | 0.072 |
| Predicted, sum of: | 0.033 | 0.047 | 0.075 |
| fluxes across differences of rho/rho0 | 0.017 | 0.022 | 0.036 |
| density change that does not match the mass flux | 0.013 | 0.019 | 0.032 |
| the dry-mass correction (`apmasscon`) | 0.003 | 0.0045 | 0.007 |

Ruled out by 2-day runs from day 100 or from the start:

- Accounting: evaporation and rain summed over every step close the budget to 0.002 mm in 2 days.
- Clipping and microphysics: 0.002 mm/day or less, with `fix_clip_water` 0 or 1.
- Rounding and time step: 0.061 mm/day in double precision against 0.057 in single; 0.067 with half the time step against 0.073.

What it means:

- It comes with deep convection; before the first clouds it is 0.002 mm/day. It adds up only in long runs, or where the water budget itself is the result.
- In RCE it carries latent heat: 1.3 W/m2 at 300 K and 2.1 at 305 K, about the energy imbalance of the air in these runs.

### The option `fix_water_mass`

It takes the water that the dynamics makes out of the vapour, with one factor for the domain, at constant temperature and dry density, whenever it reaches 1e-5 of the vapour. Off by default, so that runs keep the bits of CM1. With it, 1 day from day 100 (300 / 305 K):
the water made falls from 0.046 / 0.073 to 0.0003 / 0.0002 mm/day, for 1.3% more time per step. Not for cases with large-scale subsidence or `do_ps_tv`: it stops.

Its effect on the climate, from the state of day 60, means of days 60 to 100 with the standard deviation of the four 10-day means:

| | 300 K, off | 300 K, on | 305 K, off | 305 K, on |
|---|---|---|---|---|
| Rain, mm/day | 2.800 ± 0.005 | 2.785 ± 0.005 | 3.466 ± 0.007 | 3.447 ± 0.003 |
| Evaporation, mm/day | 2.756 ± 0.002 | 2.784 ± 0.011 | 3.399 ± 0.001 | 3.442 ± 0.015 |
| Vapour, mm | 40.61 ± 0.02 | 40.45 ± 0.06 | 61.64 ± 0.00 | 61.34 ± 0.10 |
| CAPE, J/kg | 2336 ± 3 | 2323 ± 8 | 4118 ± 4 | 4093 ± 5 |
| Energy balance of the air, W/m2 | -0.85 ± 0.05 | +0.14 ± 0.46 | -2.35 ± 0.12 | -0.85 ± 0.62 |

- After 10 days of adjustment, evaporation is 1.2 and 1.5% higher, and rain 0.4 and 0.6% lower. The made water stood in for evaporation.
- The finished runs stay usable: the shift is far smaller than the difference between two sea temperatures.
- Open: over days 70 to 100 the energy balance (radiation plus surface fluxes) is still +0.4 W/m2 at 300 K and -0.5 at 305 K. The heat that rain and ice carry is not in it.
- One run per case. These 40 days ran with the first version (5b8f21f). The merged one differs in rounding and in rare cases; over 3 h at 305 K it takes out the same 0.0695 mm/day.
