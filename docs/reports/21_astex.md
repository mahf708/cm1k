# ASTEX, a drizzling transition (24 Dec 2026)

Air followed for 40 h from 13 June 1992, 00 UTC, near the Azores: a stratocumulus deck that drizzles in its first night, over a sea that warms by 4.3 K, until it breaks up
(van der Dussen et al. 2013, [10.1002/jame.20033](https://doi.org/10.1002/jame.20033)). It is the case of the GASS/EUCLIPSE intercomparison that rains, and so the partner of [SS11](14_ss11.md).
CM1 has no such case: there is no Fortran run to compare with. The reference is the mean of six LES in de Roode et al. (2016, tables 3 and 4;
[open copy](https://repository.library.noaa.gov/view/noaa/64895/noaa_64895_DS1.pdf)).

**State:** the case runs. The 40 h runs are waiting on Frontier; results follow here.

## The case

`scripts/astex/make_case.py astex_input_v5.nc DIR` makes a run directory. `astex_input_v5.nc` is the input file of the intercomparison (2011), kept in NCAR's public
[CCPP single column model](https://github.com/NCAR/ccpp-scm/releases/tag/v7.0.0) (`raw_case_input.tar.gz`; SHA-256 `98ade4e2...516d97`). The forcing goes through the text files of [MAGPIE.md](../MAGPIE.md).

| Part | Value |
|---|---|
| Grid | 128 x 128 x 426, 35 m; levels of the file: 15 m to 540 m, 5 m from 645 to 2400 m, stretched to 3016 m |
| Start | 288 K and 10.2 g/kg of total water (specific humidity) up to 662.5 m; +5.5 K and -1.1 g/kg over 50 m; 1029 hPa |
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

- Albedo of the sea 0.08 (paper: from the height of the sun, 0.024 with the sun overhead); ozone of RRTMG's table, not that of the file.
- The air that subsidence brings in at the model top stays that of the start (`fix_top_subsidence = 1`). Air sinks by 0.7 km in 40 h, so late in the run it should be drier there.
- `sfcmodel = 3` adds a gustiness to the wind in its flux formulas, the square root of the difference in virtual potential temperature (m/s, K).
- Subgrid TKE at the start falls from 1 to 0 m2/s2 over 3 km; the file has 1 below the inversion and 0 above. Start noise (0.1 K below 600 m) is chosen here.

## Tests

- `sgs_tests`, "sfc_z0h": with one length for all, the logarithm for heat equals that for the stress; a tenth of the length lowers the moisture flux by 12 to 22% for fixed air.
- `scripts/astex/test_make_case.py` (ctest `astex_make_case`): the files from a made-up input against the known values.
- All 55 ctest entries pass on a CPU in single precision; `sgs_tests` and `restart_tests` pass on a Frontier GPU (one rank).
- Reviewed by codex and by a separate Claude, which found the two traps; claims were checked in the code and the file before a change. agy was not available.
