# MAGIC Leg 15A: stratocumulus to cumulus along a ship's track (25 Dec 2026)

A column followed for 78 h from 21 July 2013, 05:30 UTC, between Los Angeles and Honolulu. The reference is the LES (SAM) of McGibbon and Bretherton (2017,
[10.1002/2017MS000924](https://doi.org/10.1002/2017MS000924)) and the ship's observations, both as shown by Zheng et al. (2020, accepted manuscript, OSTI 1635464), Figs. 2 and 3, **read off the figures** as 3 h means.
There is no Fortran version of this case; report [14](14_ss11.md) compares the same grid and physics with the Fortran.

**Verdict:** cm1k makes the transition at the time of the published LES: cloud cover falls below 0.5 at hour 60, in SAM at about 59.7. Over 78 h the cover differs from SAM's by 0.05 (root mean square of the 3 h means).
Both miss the first break-up that the ship saw at about hour 39. Our latent heat flux is 24 W/m2 lower than SAM's. **The daytime cover of the first day is not converged at 35 m:** with 17.5 m cells it falls to 0.35, against 0.73. The break-up at hour 60 is the same on both grids.

## Set-up

| | |
|---|---|
| Forcing | E3SM case library, `MAGIC_iopfile_4scam.nc`: advection of temperature and vapour, vertical velocity, wind; SST from the case's SST file. No Coriolis force and no pressure gradient, as in E3SM's script |
| Converted by | `scripts/iop/iop2cm1k.py` ([IOP.md](../IOP.md)); the case by `scripts/magic/make_case.sh`, `testcase = 17` |
| Grid | 256 x 256 x 585, 35 m; 5 m up to 2.5 km, top 6036 m (that of SS11); moves with -3.5, -5.7 m/s |
| Physics | Morrison with Seifert-Beheng rain, 65 droplets per cm3 (47 to 92 in SAM); RRTMG; `sfcmodel = 3`, roughness 2e-4 m |
| Mean wind | nudged to the file, 0.5 h. With 3 h, the drag holds the mixed layer 0.4 to 0.8 m/s below the file |
| Mean temperature and vapour | nudged to the file above 4 to 5 km, 3 h |
| Surface pressure | that of the file (`do_ps_tv`) |
| Sun | at the ship's position (`do_sun_tv`), read off Fig. 1 of Zheng et al. |
| Start | mixed layer, cloud from 550 to 835 m, 88 g/m2 (`mixed_start.py`), with the file's mass integrals of theta and vapour up to 1500 m. The file's own sounding has no cloud and an inversion spread over 550 m |

**What differs in the SAM run:** it starts 12 h earlier; 50 m cells, 6.4 km domain, top at 25 km; humidity is nudged to the soundings in 2 days below 3 km, temperature and humidity in 30 min above;
its vertical velocity was adjusted so that the inversion follows the soundings (McGibbon and Bretherton, conference talk and poster; Zheng et al. do not mention it). The 2017 paper itself was not available to us.

## Result

![Cover, water path, inversion, fluxes and rain over 78 h](img/25_magic.png)

*Look at the cloud cover: at hour 60 the runs and SAM fall together; at hours 39 to 48 only the observations do. Bands: night.*

Baseline run A2 / SAM / observed, 3 h means (A2 from the hourly statistics; the others read off the figures):

| Hours | Cover | Liquid water path (g/m2) | Inversion (km) | Latent heat flux (W/m2) |
|---|---|---|---|---|
| 6-9 | 1.00 / 1.00 / 1.00 | 178 / 188 / 224 | 1.02 / 1.02 / 1.15 | 86 / 123 / 144 |
| 18-21 | 0.81 / 0.95 / 1.00 | 27 / 47 / 64 | 1.16 / 1.28 / 1.24 | 93 / 111 / 129 |
| 24-27 | 1.00 / 1.00 / 1.00 | 145 / 221 / 197 | 1.35 / 1.56 / 1.42 | 125 / 131 / 135 |
| 33-36 | 1.00 / 1.00 / 1.00 | 167 / 185 / 76 | 1.68 / 1.81 / 1.74 | 126 / 152 / 200 |
| 39-42 | 0.99 / 1.00 / **0.19** | 26 / 31 / 5 | 1.73 / 1.78 / 1.85 | 110 / 135 / 115 |
| 45-48 | 0.95 / 0.97 / **0.08** | 53 / 50 / 11 | 1.80 / 1.81 / 1.92 | 120 / 140 / 133 |
| 54-57 | 0.88 / 0.85 / 0.91 | 36 / 38 / 118 | 1.95 / 1.97 / 1.97 | 175 / 191 / 159 |
| 60-63 | 0.06 / 0.22 / 0.52 | 1 / 6 / 17 | 1.84 / 1.89 / 1.91 | 149 / 181 / 176 |
| 75-78 | 0.30 / 0.29 / 0.32 | 13 / 19 / 34 | 1.53 / 1.61 / 1.51 | 159 / 182 / 164 |

All 26 windows, mean difference (root mean square in brackets):

| | A2 - SAM | A2 - observed | SAM - observed |
|---|---|---|---|
| Cover | -0.02 (0.05) | +0.06 (0.30) | +0.09 (0.30) |
| Liquid water path (g/m2) | -15 (23) | -30 (64) | -14 (56) |
| Inversion (km) | -0.07 (0.09) | -0.08 (0.10) | -0.01 (0.09) |
| Latent heat flux (W/m2) | -24 (26) | -19 (32) | +5 (25) |
| Sensible heat flux (W/m2) | -5 (8) | +5 (7) | +10 (11) |

Rain at the ground is a third of SAM's or less in most windows. All values: `scripts/magic/data/`, figure: `scripts/magic/report_fig.py`.

## Variants

One change each against A2, one run each. "Break-up": first hour of at least six in a row with cover below 0.5. Differences from SAM as above, over the 3 h windows that the run has: 26 for 78 h; the rows of C2, V2 and W2 do not compare directly with the others.

| Run | Change | Hours | Break-up (hour) | Lowest hourly cover, hours 12 to 24 | Cover | Water path (g/m2) | Inversion (km) | Latent heat flux (W/m2) | Node-hours |
|---|---|---|---|---|---|---|---|---|---|
| A2 | | 78 | 60 | 0.73 | -0.02 (0.05) | -15 (23) | -0.07 (0.09) | -24 (26) | 14.2 |
| A3 | the file's sounding at the start | 78 | 60 | 0.75 | -0.06 (0.14) | -21 (35) | -0.09 (0.12) | -26 (27) | 14.0 |
| B2 | 100 droplets per cm3 | 78 | 61 | 0.71 | -0.02 (0.05) | -12 (22) | -0.04 (0.08) | -24 (25) | 14.3 |
| G2 | roughness for heat and moisture 2e-4 m (`sfc_z0h`) | 78 | 61 | 0.72 | -0.02 (0.07) | -16 (24) | -0.03 (0.07) | -13 (16) | 15.1 |
| D2 | domain 17.9 km | 78 | 60 | 0.87 | -0.02 (0.04) | -14 (22) | -0.07 (0.10) | -25 (26) | 61.0 |
| K2 | 17.5 m cells | 78 | 60 | 0.35 | -0.05 (0.12) | -29 (39) | -0.02 (0.07) | -19 (21) | 78.2 |
| S2 | the mixed layer to 1085 m, the observed inversion; 306 g/m2 | 78 | 63 | 0.94 | +0.03 (0.12) | -7 (36) | +0.14 (0.15) | -28 (30) | 16.5 |
| C2 | no nudging of temperature and vapour | 48 | | 0.70 | -0.02 (0.05) | -19 (27) | -0.08 (0.11) | -24 (26) | 8.3 |
| V2 | that nudging above 2.5 to 3 km, 0.5 h | 48 | | 0.78 | -0.02 (0.04) | -19 (26) | -0.10 (0.12) | -25 (26) | 8.2 |
| W2 | no upward motion of the forcing below 3 km for 12 h (a test, not a correction) | 30 | | 0.93 | -0.00 (0.01) | -40 (54) | -0.18 (0.23) | -24 (27) | 4.8 |

- **The time of the final break-up is robust:** hours 60 to 63 in all seven runs that got there. They share the large-scale forcing and the vertical grid, so this does not show that the time is right for the right reason; all miss the observed break-up at hour 39.
- **Cell size changes the first day.** With 17.5 m cells the cover falls to 0.35 in hour 18 (A2: 0.92 in that hour), and the water path is lower for most of the first two days. This is further from SAM and from the observations, so part of A2's agreement on day one may be compensating errors.
  The inversion and the latent heat flux are closer to SAM's. From hour 60 on the two grids agree in cover.
- **The dip in cover on the first day depends on many things.** It nearly vanishes both with a deeper layer (S2) and with a shallower one (W2), and is smaller in the larger domain. One should not rank set-ups by it.
- **The deeper start** begins with the observed inversion and water path, but then the inversion stays above the observed one, by about 0.2 km in hours 9 to 39 and 0.05 to 0.15 km later.

## What the first set of runs taught

- **Surface pressure.** The closed top keeps the dry mass. The column cools by 2 K in 12 h, and the pressure of the first runs fell 9 hPa below the file's (13 hPa at 28 h). The same theta is then colder and more
  water condenses: with our air unchanged and the file's pressure, the water path of hour 8 would be 140 instead of 181 g/m2 (estimate). The agreement of those runs with SAM in the first hours was partly this error.
  With `do_ps_tv` the hourly pressure is within 0.15 hPa of the file's.
- **Latent heat flux.** In the first set it was 81 W/m2 at hour 8, against 123 in SAM. A bulk calculation puts 24 W/m2 of the gap down to too little wind at 10 m (5.6 m/s, 7.7 in the file) and 11 to our air's humidity and temperature.
  Most of the missing wind is lost in the lowest 20 m: the wind shear at 10 m is three times what similarity theory gives. This looks like the known excess shear of LES near a wall. Finer cells (17.5 m) and coarser levels (10 m below 200 m) each
  give 7 to 8% more flux and less excess shear, but do not remove it. SS11 has the same grid (not checked there).
- **More flux does not fix the cloud.** A larger roughness for heat and moisture (run G2) gives SAM's latent heat flux in hours 21 to 24 (142 against 143 W/m2), but the same cover and water path.

## Open

- The vertical grid at the inversion (5 m) was not varied, and two horizontal grids cannot show convergence.
- The first break-up in the observations, hours 39 to 48. Neither LES has it.
- Whether our inversion rises more slowly than SAM's on the first day because of entrainment or because SAM's vertical velocity was adjusted. It cannot be told from published material.
- The air above 6 km is that of the start for the radiation. An offline estimate gives less than 2 W/m2 in the cooling of the cloud over the first 27 h; later hours were not checked.
- Second opinions: codex and agy reviewed the converter and the set-up; codex the analysis of the first 27 h.

## Cost and places

Frontier, single precision, one node of 8 GPUs: 234,151 steps at 0.206 s, 14.2 node-hours for 78 h; the ten runs of the table 235. All ran with the time step of that build (`cfl_sum = 0`); a build in which
`cfl_sum` is on by default needs `cfl_sum = 0` in `&param2` to repeat or continue them. Runs in `F/magic/runs78` (variants), analysis in `F/magic/ana`.
