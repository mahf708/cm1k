# 23. Flowers: the EUREC4A case of 2 February 2020 (24 Dec 2026)

On 2 February 2020 the trade cumulus east of Barbados formed "flowers": stratiform clouds tens of kilometres wide with clear air between them.
[Raghunathan et al. (2025)](https://doi.org/10.1029/2024MS004864) ran the day with several LES; four of them are in the public archive
([14218605](https://doi.org/10.5281/zenodo.14218605)). This report runs their setup with cm1k and compares it with those four.

**Verdict: cm1k makes flowers, but the first cloud event is weak and the second strong.** In the first event (hours 54 to 72) the liquid water path peaks at 15 g/m²,
inside the 13 to 41 g/m² of the four LES, while the rain is at or below the least of them (0.06 and 0.15 mm/day in two members, 0.16 to 1.1 in the others). After hour 72 the clouds grow again; by hour 83 the largest is 27 km wide in one member and 39 km in the other, against 17 km in MONC. Total rain is inside their range.
Moisture gathers in patches about five hours later than in MONC. We do not know why. MONC is ahead already at hour 48, and cm1k's motion near the sea is the weakest of all five models from hour 2; the WENO weights on momentum do that, but without them the patches form no faster. cm1k also has a higher cloud base, a weaker transition layer below it and smaller fluctuations of water than SAM-UW and MicroHH; whether that weakens the event is not known.
A domain twice as wide (307 km) gives the same weak first event and a second event between those of the two members.

## Runs

- Setup from the paper and its archive: 153.6 km square, 150 m, 151 levels to 8.1 km, 83 h from 31 January 2020 00 UTC, interactive RRTMG, Morrison with 400 droplets per cm³,
  hourly forcing, winds, sea temperature and surface pressure. `scripts/flowers/make_case.py` writes the case; the options it uses are in [STATE.md](../STATE.md)
  ([PR 60](https://github.com/mahf708/cm1k/pull/60), [PR 63](https://github.com/mahf708/cm1k/pull/63)). There is no Fortran twin.
- Frontier, build ff26963, single precision, 8 nodes, about 14 node-hours. Restarts gave the same bits. There is no ice.
- Two members of the 153.6 km run (the *large* or *full* run below), one run of every other model. Tables show the first member unless they say otherwise.
- The archive's MicroHH run applies the temperature advection without the Exner factor (11 to 15% too weak below 7 km) and full saturation at the sea, not 98%.
  It is a reference for the spread, not a target. Its maps, and those of SAM-UW and DALES, are not in the archive: cloud sizes compare with MONC only.

## Water and rain

![Liquid water path, rain and largest cloud](img/23_time.png)

*One-hour means over the domain; bottom: a cloud's length is the root of its area. Look at hours 58 to 66, where cm1k (thick blue) rises late and hardly rains, and at the end, where its largest cloud passes MONC's.*

Largest one-hour means over the domain, with the hour in brackets (from the statistics files; the paper's models from their archived series).

| Model | LWP, h 54 to 72 (g/m²) | Rain, h 54 to 72 (mm/day) | LWP, h 72 to 83 | Rain, h 72 to 83 | Total rain (mm) |
|---|---|---|---|---|---|
| **cm1k, 153.6 km** | 15.1 (63.0) | 0.06 (65.5) | 26.8 (81.5) | 0.64 (82.0) | 0.147 |
| cm1k, 38.4 km | 12.2 (62.5) | 0.00 | 23.1 (82.0) | 0.34 (75.0) | 0.047 |
| SAM-UW | 41.3 (62.5) | 1.09 (62.7) | 19.2 (83.0) | 0.32 (83.0) | 0.145 |
| MicroHH | 37.8 (61.0) | 0.58 (61.8) | 36.7 (80.2) | 0.98 (82.9) | 0.328 |
| DALES (to h 81) | 12.9 (63.5) | 0.16 (71.0) | 13.2 (73.5) | 0.14 (73.0) | 0.056 |
| MONC | 19.3 (61.0) | 0.46 (61.0) | 15.5 (83.0) | 0.26 (82.0) | 0.115 |

The timing of the first event is right to about two hours. In SAM-UW and MONC the first event is the larger one, in cm1k the second.

## Size of the clouds

![Maps of liquid water path](img/23_maps.png)

*The 153.6 km run from above. Scattered clouds along the wind at hour 54, clusters at hour 63, flowers 20 to 30 km wide at hour 80. The box is periodic: a cloud cut at one edge goes on at the other.*

Size is the square root of the area of a connected region with more than 0.01 kg/m² of liquid water.

| | cm1k | MONC |
|---|---|---|
| Largest cloud, h 54 to 72 (km) | 12.6 (h 65.5) | 20.2 (h 66.5) |
| Largest cloud, h 72 to 83 (km) | 27.5 (h 83, still growing) | 17.4 (h 83) |
| Cover above 0.01 kg/m², h 60 to 66 | 0.072 | 0.066 |
| Cover above 0.01 kg/m², h 78 to 83 | 0.115 | 0.053 |

The paper gives about 30 km for its LES and about 55 km for the observed flowers.

**Does the domain matter?** Mean largest cloud in the 38.4 km run, in 38.4 km parts of the large run, and in the whole large run: 2.3, 4.1 and 9.9 km at hours 60 to 66, and
7.0, 7.0 and 22.5 km at hours 78 to 83. Most of the difference is therefore sampling: a small box holds few large clouds. The cut at the edges of the parts makes their clouds smaller, and there is only one small run.

## Is it chance?

A second member of the full run, with other random numbers. First event:

| | First member | Second member | Seifert-Beheng from hour 48 | MONC |
|---|---|---|---|---|
| Spread of column vapour, 9.6 km blocks, hour 48 (kg/m²) | 0.143 | 0.161 | same run as the first | 0.264 |
| hour 54 | 0.249 | 0.279 | 0.246 | 0.649 |
| hour 60 | 0.584 | 0.578 | 0.578 | 2.116 |
| hour 66 | 0.868 | 1.018 | 0.901 | 2.166 |
| hour 72 | 0.418 | 0.845 | 0.638 | 1.354 |
| Largest cloud to hour 72 (km) | 12.6 | 25.3 | 19.0 | 20.2 |
| Largest LWP, hours 54 to 72 (g/m²) | 15.1 | 15.2 | 15.9 | 19.3 |
| Largest rain, hours 54 to 72 (mm/day) | 0.06 | 0.15 | 0.15 | 0.46 |
| Rain, hours 48 to 72 (mm) | 0.010 | 0.037 | 0.035 | 0.094 |

**The slow build-up is not chance, the size of the clouds after it is.** Until hour 63 the two members agree within 12% in the spread of vapour, and MONC has two to four times as much from hour 54 on. Once it rains they part: at hour 72 the largest cloud is 4.7 km in one and 25.3 km in the other.
Cloud size and rain after about hour 64 therefore say little about a model when there is one run, in the paper as here. The spread of vapour before that is the safer measure.

Second event, hours 72 to 83:

| | First member | Second member | MicroHH | SAM-UW | DALES | MONC |
|---|---|---|---|---|---|---|
| Largest LWP (g/m²) | 26.8 | 28.0 | 36.7 | 19.2 | 13.2 | 15.5 |
| Largest rain (mm/day) | 0.64 | 0.58 | 0.98 | 0.32 | 0.14 | 0.26 |
| Rain, whole run (mm) | 0.147 | 0.188 | 0.328 | 0.145 | 0.056 | 0.115 |
| Largest cloud (km) | 27.5 | 39.2 | no maps | no maps | no maps | 17.4 |

Both members have a strong second event, behind MicroHH only. The size of the clouds is again a matter of chance: the second member keeps its large clouds from the first event, the first member loses them.

## Why the first event is weak

What it is not, as far as one run can say:

- **The mean state.** At hour 48 the column holds 20.2 kg/m² of vapour (the others 20.1 to 20.3), and the inversion is at 1270 m, between SAM-UW and MicroHH. Below 500 m cm1k is 0.2 to 0.8 g/kg drier.
- **The surface fluxes.** The roughness of the scheme lies between those of SAM-UW and MicroHH.
- **The surface pressure.** With a closed lid it drifted up to 11 hPa above ERA5 as the column warmed. `do_ps_tv` holds it within 0.2 hPa. In the small box the mean liquid water path of hours 60 to 66 went from 7 to 8.8 g/m², still without rain.

What is different is the pattern of moisture. The spread of column vapour between blocks of 9.6 km:

| Hour | cm1k (kg/m²) | MONC (kg/m²) |
|---|---|---|
| 48 | 0.14 | 0.26 |
| 54 | 0.25 | 0.65 |
| 60 | 0.58 | 2.12 |

cm1k's patches run about five hours behind. Its updrafts are weaker as well: the spread of vertical velocity between 800 and 1500 m at hour 12 is 0.14 m/s, against 0.19 to 0.27 m/s.

**Two tests from hour 48**, in the large box (hour of the peak in brackets):

| Hours 54 to 72 | Full run (WENO, KK2000 rain) | Centred advection of scalars | Seifert-Beheng rain | MONC |
|---|---|---|---|---|
| Largest LWP (g/m²) | 15.1 (63.0) | 14.1 (61.5) | 15.9 (63.5) | 19.3 (61.0) |
| Largest rain (mm/day) | 0.06 (65.5) | 0.00 | 0.15 | 0.46 (61.0) |
| Largest cloud (km) | 12.6 (65.5) | 3.2 (60.0) | 19.0 | 20.2 (66.5) |
| Spread of column vapour, 9.6 km blocks, hour 63 (kg/m²) | 0.94 | 0.10 | 0.93 | 2.57 |
| Cover above 0.001 kg/m², hour 60 | 0.09 | 0.23 | 0.09 | 0.07 |

- **Advection: not a clean test.** The 6th-order centred scheme has no diffusion, and above the clouds there is next to no subgrid mixing, so noise at the grid scale grows there: vertical motion above 3.5 km was the strongest in the domain in 53 of 288 records, up to 15 m/s,
  and never in the full run. By hour 54 that noise was gone, but it may have disturbed the clouds. They stayed small, thin and scattered; whether the scheme or the noise did it, this run cannot say. Our guess that the 5th-order upwind scheme damps the small eddies too much is neither shown nor refuted.
- **Rain scheme: no effect that one run can show.** Larger clouds late (19 km) and more rain, but a second member with the usual rain does as well (next table). Before the rain nothing changes.
- MONC has nearly twice our spread at hour 48, before any rain in either model. The difference therefore starts in the first two days, where neither test looks. MONC is the only model with maps, so "late" is measured against one run.

Centred advection from hour 0 in the small box, values at hour 23.5. The same noise appears for short times (up to 5 m/s), so the numbers are indications:

| | WENO (as in the full run) | Momentum centred | Momentum and scalars centred | SAM-UW / MicroHH / DALES |
|---|---|---|---|---|
| Spread of vertical velocity, 0 to 400 m (m/s) | 0.24 | 0.30 | 0.43 | 0.29 / 0.26 / 0.31 |
| Spread of vertical velocity, 800 to 1500 m (m/s) | 0.12 | 0.13 | 0.21 | 0.16 / 0.17 / 0.27 |
| Spread of total water, 400 to 800 m (g/kg) | 0.38 | 0.32 | 0.30 | 0.46 / 0.53 / 0.37 |
| Columns with cloud | 0.11 | 0.09 | 0.22 | defined differently |
| Liquid water path (g/m²) | 5.0 | 3.1 | 4.9 | |

With both centred the motion in the cloud layer is within the range of the others, but below cloud it is too strong, the moisture varies too little, and the cloud cover doubles without more water. With centred scalars alone the noise reached 31 m/s and the run failed at hour 18.
A fair test needs some diffusion of the noise above the clouds; cm1k has none for these schemes.

**Hours 0 to 48**, where the gap opens (all runs with WENO):

| Hour | Column vapour between 9.6 km blocks, cm1k / MONC (kg/m²) | Between 19.2 km blocks | Share of the variance at wavelengths above 10 km |
|---|---|---|---|
| 6 | 0.035 / 0.045 | 0.011 / 0.015 | 0.08 / 0.13 |
| 12 | 0.055 / 0.075 | 0.026 / 0.030 | 0.12 / 0.25 |
| 18 | 0.049 / 0.085 | 0.030 / 0.037 | 0.13 / 0.38 |
| 30 | 0.10 / 0.22 | 0.06 / 0.11 | 0.19 / 0.54 |
| 48 | 0.14 / 0.26 | 0.09 / 0.18 | 0.16 / 0.40 |

- cm1k falls behind near the sea first. From hour 2 its vertical motion below 200 m is the weakest of the five models (next table), and its 10 m wind is mostly the lowest (hour 12: 6.5 m/s, the others 6.8 to 7.4). The spread of total water at 400 to 700 m follows from about hour 8.
- MONC may be partly the outlier: the paper's Fig. 15d shows no early growth in MicroHH, which still has a strong first event.
- The first noise is an unlikely cause: MicroHH starts with the least. In four MicroHH runs of the archive with other random numbers the first peak of the liquid water path ranges from 43 to 55 g/m².

Spread of the vertical velocity, 0 to 200 m (m/s; one-hour means of the variance on w levels; SAM-UW stores it on scalar levels, which could make it about 4% too low):

| Hour | cm1k | cm1k, momentum centred | MicroHH | DALES | MONC | SAM-UW |
|---|---|---|---|---|---|---|
| 2 | 0.218 | 0.296 | 0.257 | 0.281 | 0.281 | 0.281 |
| 12 | 0.233 | 0.296 | 0.257 | 0.295 | 0.296 | 0.314 |
| 23.5 | 0.210 | 0.279 | 0.232 | 0.292 | 0.244 | 0.283 |
| 48 (153.6 km) | 0.239 | not run | 0.277 | 0.380 | 0.272 | 0.330 |

cm1k is 9 to 37% too low. Tests in the small box, values at hour 12:

| Run | Spread of vertical velocity, 0 to 200 m (m/s) | 10 m wind (m/s) | Latent heat (W/m²) | Spread of total water, 400 to 700 m (g/kg) | Mean water at 300 m, hour 24 (g/kg) |
|---|---|---|---|---|---|
| As in the full run | 0.233 | 6.54 | 126 | 0.417 | 13.59 |
| Momentum: 5th order without WENO weights (`advwenov = 0`) | 0.265 | 6.62 | 129 | 0.344 | 13.57 |
| Momentum: 6th order centred | 0.296 | 6.78 | 133 | 0.329 | 13.67 |
| One mixing length (`tconfig = 1`) | 0.230 | 6.87 | 137 | 0.408 | 13.82 |
| `advwenov = 0` and `tconfig = 1` | 0.263 | 6.88 | 139 | 0.350 | 13.75 |
| Half the mixing of heat and water | 0.234 | 6.56 | 123 | 0.404 | 13.57 |
| Half mixing and `tconfig = 1` | 0.239 | 6.86 | 135 | 0.399 | 13.77 |
| MicroHH | 0.257 | 7.10 | 140 | 0.577 | 13.73 |
| SAM-UW | 0.314 | 7.37 | 133 | 0.509 | 13.90 |
| MONC | 0.296 | 7.33 | 135 | not in the file | 14.24 (vapour) |
| DALES | 0.295 | 6.78 | not compared | 0.411 | 12.92 (specific humidity) |

- **The WENO weights on momentum weaken the motion near the sea.** Without them it is within about 3% of MicroHH at the five hours checked, with no noise above the clouds. The spread of total water falls, though, away from the others.
- **Separate mixing lengths weaken the wind and dry the air below cloud.** One length brings the wind, the latent heat flux and the water below cloud closer to the others and leaves the vertical motion as it is.
- **In the small box neither speeds up the patches.** No setting increases the spread of column vapour between 4.8 km blocks by hour 18, and the small box cannot show the growth between hours 24 and 60.
- Together the first two settings keep both gains, without noise above the clouds. The spread of total water stays 16% below that of the run with the usual settings.

**Both settings in the large box, to hour 66: the patches form no faster.**

| | First member | Second member | Both settings | MONC |
|---|---|---|---|---|
| Spread of column vapour, 9.6 km blocks, hour 54 (kg/m²) | 0.249 | 0.279 | 0.230 | 0.649 |
| hour 60 | 0.584 | 0.578 | 0.611 | 2.116 |
| hour 63 | 0.942 | 0.905 | 0.893 | 2.571 |
| Largest LWP to hour 66 (g/m²) | 15.1 | 15.2 | 14.6 | 19.3 |
| Mean rain, hours 60 to 66 (mm/day) | 0.032 | 0.045 | 0.057 | 0.300 |
| Water at 300 m, hour 48 (g/kg) | 12.97 | | 12.91 | 13.83 (vapour) |
| Water at 1000 m, hour 48 (g/kg) | 10.27 | | 10.62 | 8.90 (vapour) |

The stronger motion, wind and evaporation of the first day are there in the large box too, but the extra water does not stay below cloud. By hour 48 it sits near 1000 m, where cm1k is moister than the three models with the stronger event (10.07 in MicroHH, 9.38 in SAM-UW).

**Water below cloud and the first event.** Hours 48 to 57 at 300 m:

| Model | Water (g/kg) | Change since the start | Largest LWP (g/m²) | Rain to hour 72 (mm) |
|---|---|---|---|---|
| MONC (vapour) | 13.46 | +0.30 | 19.3 | 0.094 |
| SAM-UW | 13.17 | +0.20 | 41.3 | 0.103 |
| MicroHH | 12.80 | -0.16 | 37.8 | 0.112 |
| cm1k | 12.67 | -0.45 | 15.1 | 0.010 |
| DALES | 11.85 | -0.95 | 12.9 | 0.025 |

The three models that are moister than cm1k have the stronger event, but among them the order does not hold, and DALES is drier and rains more. Five models that differ in much else support a link; they do not prove it.
The files define water as mixing ratio or as specific humidity (0.17 g/kg apart here) and not every label seems right, so the gap to MicroHH is uncertain; the change since the start avoids most of that.

## Water budget of the first two days

Does cm1k carry too much water out of the layer below cloud, or apply another forcing? Neither. Layer 0 to 500 m, hours 6 to 48, kg/m² per day, from the files of each model:

| Model | Change | Evaporation | Flux out at 500 m | Advection | Subsidence | Not explained |
|---|---|---|---|---|---|---|
| cm1k (both members) | -0.05 | 3.53 | 3.55 | 0.04 | -0.07 | 0.01 |
| cm1k, both settings | -0.08 | 3.94 | 4.01 | 0.04 | -0.05 | 0.00 |
| SAM-UW | 0.07 | 3.60 | 3.48 | 0.04 | -0.09 | -0.01 |
| MicroHH | 0.06 | 3.62 | 3.51 | 0.04 | -0.10 | 0.00 |
| DALES | -0.26 | 2.80 | 3.06 | 0.04 | -0.04 | -0.01 |
| MONC | 0.15 | 3.22 | 3.29 | 0.04 | -0.08 | **0.25** |

- cm1k dries through 2 to 3% less evaporation and 1 to 2% more export than SAM-UW and MicroHH. No single term stands out.
- **MONC's budget does not close.** The unexplained source, about 0.8 g/kg in 42 hours, is as large as its lead over cm1k below cloud at hour 48. An evaporation 14% above the reported one would close it, which we cannot check. So its moist layer is weak evidence, and it is also the only model with maps: how late cm1k's patches are is measured against this run.
- The large-scale terms are the same in all models (inferred from the budgets; only MicroHH stores them). Nudging acts above 5 km only, and it does not rain before hour 48.
- The layer below cloud is as warm as in SAM-UW, MicroHH and MONC, and 2 to 7% deeper, which explains 0.1 g/kg at most (estimate).

What does differ is the layer around cloud base. Hours 6 to 48:

| | cm1k | cm1k, both settings | SAM-UW | MicroHH | MONC | DALES |
|---|---|---|---|---|---|---|
| Water at 50 to 250 m minus 650 to 850 m (g/kg) | 1.28 | 1.22 | 1.92 | 1.84 | 1.94 | 1.24 |
| Water at 50 to 250 m minus 200 m above the model's own cloud base (g/kg) | 1.71 | 1.77 | 2.18 | 2.06 | 2.05 | 1.84 |
| Cloud base (m) | 644 | 659 | 589 | 597 | 567 | 654 |
| Spread of water at cloud base (g/kg) | 0.46 | | 0.58 | 0.67 | not in the file | 0.55 |
| Spread of vertical velocity at cloud base (m/s) | 0.21 | | 0.24 | 0.22 | 0.19 | 0.25 |
| Correlation of the two | 0.36 | | 0.25 | 0.23 | not in the file | 0.22 |

- At fixed heights cm1k needs a third less humidity contrast for the same flux. **About half of that comes from its higher cloud base**; relative to cloud base the contrast is 17 to 22% smaller than in SAM-UW, MicroHH and MONC. DALES, also with a weak first event, is then close to MicroHH and MONC, so the contrast does not separate weak from strong events.
- The steepest gradient of water in the transition layer is 5.8 g/kg per km in cm1k and 7.7 to 10.7 in the other four.
- The motion at cloud base is normal, but water varies less and goes with the motion more closely. Subgrid mixing carries only 2.5% of the flux there.
- **The WENO weights on scalars are not the reason.** Without them (`advwenos = 0`, small box to hour 24) the spread of water at cloud base rises by 7 to 8%, outside the range of same-sized parts of the full run, but SAM-UW, MicroHH and DALES are 20 to 45% higher. The contrast and the transition layer do not come closer,
  and the moist patches are not stronger. Cloud water above 900 m doubles, as a wider sheet below the inversion. No noise above the clouds and no negative vapour in the output.
- The height of the cloud base depends on its definition by 10 to 20 m, so the 50 to 80 m between cm1k and the three are uncertain by that much.

## A crash found on the way

Centred advection left vapour of -3e-19 kg/kg. The theta-e statistic took a power of the negative humidity, became NaN, and writing it stopped the run at hour 58.8. Statistics and profiles now treat such vapour as 0;
where vapour is not negative nothing changes.

## A domain twice as wide

307.2 km, settings of the first member, 83 h, 33.7 node-hours on 16 nodes (25 Dec 2026). Restart exact, surface pressure within 0.2 hPa of ERA5. *Quarters* are the four 153.6 km parts of this run, cut open at their edges. A *flower* is a patch at least 5 km long
where the 3 km mean of cloud and rain water exceeds 0.05 kg/m²; numbers are per (153.6 km)². Means over the hours given:

| | 307 km | Its quarters | First member | Second member | MONC |
|---|---|---|---|---|---|
| **Hours 60 to 66** | | | | | |
| Spread of column vapour, 9.6 km blocks (kg/m²) | 0.82 | 0.72 to 0.94 | 0.85 | 0.86 | 2.38 |
| Spread of column vapour, 38.4 km blocks (kg/m²) | 0.31 | 0.25 to 0.38 | 0.29 | 0.34 | 1.39 |
| Largest cloud (km) | 13.1 | 8.5 to 12.9 | 9.6 | 10.4 | 16.8 |
| Flowers | 10.0 | 9.2 to 10.9 | 11.8 | 10.5 | 7.6 |
| Distance to the nearest flower (km) | 27 | 28 to 32 | 27 | 24 | 35 |
| Cloud and rain water (g/m²) | 12.1 | 10.6 to 14.9 | 12.0 | 12.3 | 14.7 |
| **Hours 77 to 83** | | | | | |
| Spread of column vapour, 9.6 km blocks (kg/m²) | 1.41 | 1.07 to 1.47 | 1.12 | 1.65 | 0.88 |
| Spread of column vapour, 38.4 km blocks (kg/m²) | 1.17 | 0.78 to 1.21 | 0.74 | 1.41 | 0.58 |
| Largest cloud (km) | 28.5 | 18.1 to 26.2 | 21.5 | 29.2 | 7.6 |
| Flowers | 8.3 | 8.4 to 10.8 | 7.1 | 7.8 | 4.4 |
| Distance to the nearest flower (km) | 25 | 27 to 32 | 25 | 19 | 24 |
| Cloud and rain water (g/m²) | 22.1 | 15.9 to 31.2 | 21.9 | 23.4 | 7.8 |

- **First event: the box does not matter.** At hour 60 the spread between 9.6 km blocks is 0.55 kg/m² against 0.58 in both members, and 2.12 in MONC. 153.6 km is wide enough, and box size does not explain the gap.
- **After it, chance is as large between quarters as between runs.** At hour 83 their cloud and rain water goes from 16 to 43 g/m². The second event of the large box lies between the two members (largest cloud 37 km, against 27 and 39).
- **Flowers do not reach the observed 55 km.** What does appear late is a pattern wider than the small box: the spread between the four quarters is 0.66 kg/m² at hour 83, which a 153.6 km box cannot hold. Whether it changes the second event one run cannot show.
- Distances between flowers are rough, with about ten flowers per small box.

## What a larger domain costs

Scaled by area from the 153.6 km run, 83 h at 150 m, ±30%, before the 307 km run (which took 33.7 node-hours and holds 0.18 TB):

| Domain | Nodes | Time | Node-hours | Output |
|---|---|---|---|---|
| 307.2 km | 16 | 2 h | 30 | 1.1 TB, or 0.2 TB with only two restarts kept |
| 614.4 km | 64 | 2 h | 120 | 4.4 TB, or 0.9 TB |

The 614 km run is not worth its cost for the first event. For hours after about 66, several members at 153.6 km tell more than one wider run.

## Open

1. The cause of the weak first event and of the small fluctuations of water at cloud base. No setting tested here explains them, nor does the size of the box.
2. Whether the wide patterns of the last hours change the second event: this needs several runs.

## Scripts

`scripts/flowers/cloud_size.py` (largest cloud; `--parts` for the parts of the large box), `compare_models.py` (tables and figures above) and `compare.py` (one run against SAM-UW and MicroHH: series, profiles, cost).
They read run directories and the files of the paper's archive.
