# ASTEX, a drizzling transition (24 Dec 2026)

Air followed for 40 h from 13 June 1992, 00 UTC, near the Azores: a stratocumulus deck that drizzles in its first night, over a sea that warms by 4.3 K, until it breaks up
(van der Dussen et al. 2013, [10.1002/jame.20033](https://doi.org/10.1002/jame.20033)). It is the case of the GASS/EUCLIPSE intercomparison that rains, and so the partner of [SS11](14_ss11.md).
CM1 has no such case: there is no Fortran run to compare with. The reference is the mean of six LES in de Roode et al. (2016, tables 3 and 4;
[open copy](https://repository.library.noaa.gov/view/noaa/64895/noaa_64895_DS1.pdf)).

**State:** ten runs of 40 h on Frontier. With the pressure held, inversion, entrainment, cover and latent heat flux follow the six LES within or close to their spread. Two things do not fit: the first
night has 20% too much liquid water, which goes away with slower drizzle (see below), and the sensible heat flux from hour 22 on is too low. The deck thins to 5 to 16 g/m2 but still covers 90 to 97% of the sky at hour 40.

## Results

`ref_ps` is the reference run: 100 droplets per cm3, the rain of Khairoutdinov and Kogan (KK), 4.5 km, surface pressure held at 1029 hPa. Means over the paper's periods, the first two hours left out;
paper: mean ± one standard deviation of six LES.

| `ref_ps` / paper | Hours 3 to 6 | 7 to 21 | 22 to 30 | 31 to 40 |
|---|---|---|---|---|
| Liquid water path (g/m2) | **254** / 210 ± 20 | **156** / 130 ± 20 | 92 / 80 ± 20 | 32 / 30 ± 10 |
| Cloud cover | 1 / 1 | 0.9997 / 0.9994 ± 0.0004 | 0.999 / 0.996 ± 0.005 | 0.98 / 0.8 ± 0.2 |
| Inversion (m) | 757 / 770 ± 20 | 1013 / 1060 ± 50 | **1421** / 1480 ± 50 | **1690** / 1770 ± 60 |
| Entrainment (cm/s) | 0.97 / 1.1 ± 0.2 | 1.14 / 1.21 ± 0.08 | 1.46 / 1.49 ± 0.04 | 0.66 / 0.71 ± 0.08 |
| Sensible heat (W/m2) | **8.4** / 7 ± 1 | 13.9 / 14 ± 1 | **4.3** / 5.6 ± 0.8 | **1.3** / 2.1 ± 0.2 |
| Latent heat (W/m2) | 57 / 60 ± 10 | 98 / 100 ± 10 | 91 / 94 ± 7 | 58 / 56 ± 6 |

Bold: outside one standard deviation.

![Five of the runs against the six LES](img/21_astex.png)

*Hourly means of five runs; grey: mean and one standard deviation of the six LES over each period.*

Liquid water path (g/m2) of all runs. The first set lets the surface pressure drift, the second holds it. SB: rain of Seifert and Beheng.

| Run | What differs | 3 to 6 | 7 to 21 | 22 to 30 | 31 to 40 |
|---|---|---|---|---|---|
| Paper | | 210 ± 20 | 130 ± 20 | 80 ± 20 | 30 ± 10 |
| `ref` | first set | 254 | 149 | 100 | 31 |
| `ref2` | other start noise | 258 | 147 | 99 | 30 |
| `sb` | SB | 257 | 146 | 95 | 31 |
| `z0h_scheme` | the scheme's roughness for heat | 253 | 151 | 116 | 44 |
| `wide` | 9 km | 255 | 151 | 116 | 39 |
| `ref_ps` | second set | 254 | 156 | 92 | 32 |
| `n50` | 50 droplets per cm3 | 212 | 128 | 103 | 49 |
| `n150` | 150 droplets per cm3 | 260 | 171 | 81 | 22 |
| `sb2` | SB, other start noise | 255 | 150 | 95 | 30 |
| `sbwide` | SB, 9 km | 254 | 151 | 109 | 41 |

- **First night.** 254 g/m2 against 210 ± 20: see the next section. Only 50 droplets per cm3 come to the paper's value, but then the inversion (741 m) and the entrainment (0.84 cm/s) are too low.
- **Droplet number.** Its order turns round: more droplets hold more water in the first 16 h and less from hour 18. No single number fits both nights.
- **Domain.** 9 km has 15 to 16% more liquid water than 4.5 km in hours 22 to 30, in both pairs (`wide` and `ref`, `sbwide` and `sb2`), and about a third more in hours 31 to 40; the lead is gone by hour 40.
  `ref` and `ref2` differ by about 3% or less. `sbwide` rains up to 1.9 mm/day at hours 32 to 34 and its partners hardly at all: one run, so perhaps chance.
- **Surface pressure.** Left free, it is 3.6 hPa too high at hour 18, which takes about a fifth of the liquid water (`ref` 53, `ref_ps` 68 g/m2 at hour 18). It comes back by hour 30.
- **Roughness.** With the scheme's own length the latent heat flux of hours 7 to 21 is 85 W/m2, outside the paper's 100 ± 10, and the inversion is 80 to 130 m too low from there on.
- **Noise.** The inversion of `ref` and `ref2` differs by 42 m in the last period, so differences of that size between single runs mean little.

## Why the first night holds too much water

Rain scheme, domain, surface pressure, roughness for heat and start noise move the 254 g/m2 by 2% or less. Seven more runs of 6 h, each `ref_ps` with one change (hours 3 to 6; Frontier job 6228417, build of e2453fa):

| Change | Liquid water (g/m2) | Entrainment (cm/s) | Inversion (m) | Surface rain (mm/day) |
|---|---|---|---|---|
| Paper | 210 ± 20 | 1.1 ± 0.2 | 770 ± 20 | |
| none (`ref_ps`) | 254 | 0.97 | 757 | 0.24 |
| other start noise | 255 | 0.96 | 757 | 0.23 |
| 17.5 m columns | 248 | 1.10 | 776 | 0.21 |
| levels halved, 2.5 m in the cloud | 257 | 0.81 | 739 | 0.25 |
| no WENO for scalars (`advwenos = 0`) | 260 | 0.87 | 746 | 0.26 |
| Beard's fall speeds of rain (`rain_fall = 2`) | 242 | 0.98 | 758 | 0.38 |
| radiation every 10 s | 254 | 0.95 | 757 | 0.23 |
| the file's ozone, and its air above the model top | 251 | 0.98 | 757 | 0.22 |

- None of these closes the gap of 44 g/m2. The largest effect is 12, from Beard's fall speeds: slower than Morrison's for drizzle, but with more rain in the cloud and at the
  surface. Changes of 3 g/m2 are within the spread of the start noise (`ref` and `ref2`). Finer columns and finer levels work against each other;
  both together were not run.
- **The fall speed of drizzle can account for the gap.** With the speeds published with the rain scheme (`rain_fall = 1`) hours 3 to 6 hold 204 g/m2. Slow drops stay longer in the cloud and collect more
  water. That is agreement, not proof: for drizzle these speeds are slower than Beard's accurate ones ([report 19](19_dycoms.md)), so the published LES may owe part of their lower water to them. That DALES uses them is
  assumed; the paper does not say so in the parts read.

The paper's figures 14 and 15 set liquid water and entrainment against rain at cloud base over the first 12 h. Two more runs of 12 h (jobs 6228714 and 6228932) beside them:

| Run | Liquid water (g/m2) | Rain at cloud base (W/m2) | Entrainment (cm/s) | Paper's water at that rain (g/m2) |
|---|---|---|---|---|
| `ref_ps` | 241 | 22 | 0.99 | 207 |
| `n50` | 194 | 44 | 0.91 | 154 |
| `rain_fall = 1` | 186 | 37 | 0.93 | 170 |
| 17.5 m columns, `rain_fall = 2` | 217 | 20 | 1.12 | 213 |
| DALES, same rain formation, 100 droplets | 172 | 35 | 1.07 | |
| SAM | 185 | 30 | 1.18 | |
| DHARMA | 227 | 17 | 1.27 | |
| UCLA LES | 229 | 10 | 1.29 | |

- The models' values are measured in the figures. The last column is a straight line through ten of the paper's runs (they scatter by 7 g/m2 about it; EULAG, far off it, is left out). Our rain at cloud base comes
  from one snapshot every 2 h and is good to about 25%, which is 15 g/m2 in the last column for `ref_ps`. One run of each kind.
- At 35 m our runs hold 16 to 40 g/m2 more water than the paper's at the same rain. With 17.5 m columns and Beard's speeds that shrinks to 4.
- That set-up is the best founded here: in hours 3 to 6 its entrainment (1.12 cm/s), inversion (776 m) and heat fluxes (7.3 and 58 W/m2) are within the paper's spread, its liquid water (237 g/m2) 7 above it.
  With `rain_fall = 1` the entrainment (0.92) and the latent heat flux (51 W/m2) are low but within it, the sensible heat flux (8.9 W/m2) is not.
- No run has single-point spikes in w or theta.

## The case

`scripts/astex/make_case.py astex_input_v5.nc DIR` makes a run directory. `astex_input_v5.nc` is the input file of the intercomparison (2011), kept in NCAR's public
[CCPP single column model](https://github.com/NCAR/ccpp-scm/releases/tag/v7.0.0) (`raw_case_input.tar.gz`; SHA-256 `98ade4e2...516d97`). The forcing goes through the text files of [MAGPIE.md](../MAGPIE.md).

| Part | Value |
|---|---|
| Grid | 128 x 128 x 426, 35 m; levels of the file: 15 m to 540 m, 5 m from 645 to 2400 m, stretched to 3016 m |
| Start | 288 K and 10.2 g/kg of total water (specific humidity) up to 662.5 m; +5.5 K and -1.1 g/kg over 50 m; 1029 hPa |
| Surface pressure | 1029 hPa throughout (`do_ps_tv`; not in the first set of runs) |
| Sea surface | 290.36 to 294.63 K, hourly |
| Subsidence | -D min(z, 1600 m), D from 5e-6 to 1e-6 1/s; no advection |
| Wind | geostrophic wind of the file, f of 34 N, no nudging below the damping layer at 2400 m |
| Surface | one roughness length, 2e-4 m, for wind, heat and moisture (`sfc_z0h`) |
| Clouds, radiation | Morrison with 100 droplets per cm3 and the rain of Khairoutdinov and Kogan (2000); RRTMG every 60 s |

## Two traps

1. **Roughness.** `sfcmodel = 3` makes its own roughness length for heat and moisture, about a tenth of 2e-4 m here. The paper uses 2e-4 m for all. One minute after the start the latent
   heat flux is 58 W/m2 with the scheme's length and 70 W/m2 with the paper's. The new option `sfc_z0h` sets it. In the paper's own test a tenth of the length took 10 to 15% off that flux.
2. **Geostrophic wind.** The file's value of an hour holds until the next hour: held, it turns the wind as the file's own wind of the free air turns (within 0.04 m/s over 40 h, with the
   f of 34 N). cm1k interpolates between times, so the script writes each hour twice, at its start and 1 s before its end.

## What differs from the paper

- In the first set of runs, started before `do_ps_tv` existed, the surface pressure drifts, because the closed top keeps the mass: 1028.3 hPa at hour 8, 1032.6 at hour 18, 1029.6 at hour 30, 1030.1 at
  hour 40. The second set holds it, within 0.09 hPa over the 40 h.
- Albedo of the sea 0.08 (paper: from the height of the sun, 0.024 with the sun overhead); ozone of RRTMG's table, not that of the file.
- The air that subsidence brings in at the model top stays that of the start (`fix_top_subsidence = 1`). Air sinks by 0.7 km in 40 h, so late in the run it should be drier there.
- `sfcmodel = 3` adds a gustiness to the wind in its flux formulas, the square root of the difference in virtual potential temperature (m/s, K).
- Subgrid TKE at the start falls from 1 to 0 m2/s2 over 3 km; the file has 1 below the inversion and 0 above. Start noise (0.1 K below 600 m) is chosen here.

## Tests

- `sgs_tests`, "sfc_z0h": with one length for all, the logarithm for heat equals that for the stress; a tenth of the length lowers the moisture flux by 12 to 22% for fixed air.
- `do_ps_tv` in this case: 1 h on a CPU with 16 x 16 columns stays within 0.03 hPa of 1029 hPa; without it the pressure falls by 0.13 hPa. On a Frontier GPU, main at e2453fa with it off gives the
  checksums of the first set's build over 20 steps.
- `scripts/astex/test_make_case.py` (ctest `astex_make_case`): the files from a made-up input against the known values.
- All 55 ctest entries pass on a CPU in single precision; `sgs_tests` and `restart_tests` pass on a Frontier GPU (one rank).
- Reviewed by codex and by a separate Claude, which found the two traps; claims were checked in the code and the file before a change. agy was not available.
