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

New options of cm1k, all off by default: `rad_fixed_sza` with `rad_sza_deg` and `rad_fixed_solcon` (as in cm1-ucla `a80574e`), `rad_rcemip_ozone`, `rad_no_cfc`, `sfc_min_wind` ([STATE.md](../STATE.md)).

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
