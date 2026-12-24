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

## GATE at 1600 to 200 m

![Rain, CAPE and cloud cover](img/18_gate.png)

*Left, middle: runs on the full 204.8 km domain beside Fig. 3 of the paper (rain: means of the hour before; the paper's curves were read off the figure). The burst of rain appears at 400 and 200 m.
Right: the same 400 m clouds have a cover between 18 and 100%, depending on what counts as cloudy.*

Frontier, single precision, 24 h, code `00e9c51`. Means of hours 12 to 24; cover: columns with a point of cloud water plus ice above 1e-5 kg/kg.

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

- Rain and latent heat agree with the paper. The budget nearly forces the rain, so its mean is a weak test. Its spread between single hours is several mm/day in all runs.
- CAPE is 5 to 12% lower, most at 200 m, and the sensible heat 12 to 17% higher than in SAM. Not explained; schemes for microphysics, mixing and surface all differ.
- The first deep convection comes 1 to 2 h earlier than in SAM and CAPE peaks near 1,600 J/kg against 1,960. At 400 and 200 m the rain peaks at 22.5 mm/day (mean of an hour) near hour 5.6, in the paper at 26 near hour 7.2;
  the coarser runs rise without a peak.
- The three 800 m runs show how much the start matters: 0.4 mm/day of rain, 30 J/kg of CAPE. The rain does not change steadily with the grid (13.2, 11.7, 13.1 mm/day at 800, 400, 200 m).
  CAPE falls at each step, by 26 to 36 J/kg, about as much as the 800 m runs differ among themselves: with one run each, a trend is likely but not shown.

**Cloud cover.** The paper gives no definition. At 400 m (hours 12 to 24) an optical depth above 3 gives 26%, above 1 39%, above 0.1 100%; a path above 20 g/m2 29%. At 10 to 12 km
83 to 92% of the domain has more than 1e-6 kg/kg of cloud, but only 4 to 14% more than 1e-5. So the difference in the table can be one of definition, and the comparison decides nothing. (Optical depth: drops from 100 per cm3, ice crystals of 30 um, both assumed.)

**Water and mass.** The change of vapour and condensate plus rain minus evaporation is 9.95 to 9.96 mm in 24 h in the runs at 1600, 800 and 400 m; the forcing puts in 9.96. The surface pressure falls by 0.1 hPa
in 24 h, so the drift that a closed lid causes in the flowers case does not matter here.

**Restart.** At 200 m, 500 steps repeated from the restart file of hour 21 have the checksums of the straight run (AMD GPUs, 64 ranks).

**Cost.** At 200 m 0.124 s per step on 64 GPUs, 21,302 steps, 47 minutes with output: 6.3 node-hours. At 400 m 0.114 s per step on 16 GPUs with a mean step of 4.6 s: 1.2 node-hours for the 24 h.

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

## Still to come

GATE at the paper's 100 m. RCE at 295, 300 and 305 K: at day 12.5 of 100, not yet in equilibrium.
