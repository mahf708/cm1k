# Deep convection over land: LBA, `testcase = 20` (24 Dec 2026)

The morning of 23 February 1999 in Rondônia, from shallow to deep convection in six hours (Grabowski et al. 2006,
[10.1256/qj.04.147](https://doi.org/10.1256/qj.04.147); Khairoutdinov and Randall 2006, [10.1175/JAS3810.1](https://doi.org/10.1175/JAS3810.1); constant fluxes: Böing et al. 2012,
[10.1175/JAS-D-11-0317.1](https://doi.org/10.1175/JAS-D-11-0317.1)). The Fortran is `mchinita/cm1-ucla` `a80574e` (private), case `les_LBA`.

**Verdict:** cm1k has the same bits as the Fortran on a CPU, in single and double precision, also in rain and graupel,
and Frontier's GPUs have the bits of the CPU in single precision. At full size (154 km, 100 m) the clouds go from shallow to deep, with the stages of Khairoutdinov and Randall
in the right order, but the clouds are lower: the highest is at 8 km at 12:30, when the paper has its first tops of 12 km, and at 10 to 12 km an hour later. The paper's radiative cooling,
no nudging of the wind, weaker surface drag and another realization do not change this.

## What was ported

| Part | Fortran | cm1k |
|---|---|---|
| Surface layer with prescribed fluxes in W/m2 (`sfcmodel = 5`), roughness of forest (`lu0 = 13`: 0.5 m) | sfcphys.F, `cm1most` | `surface/cm1k_surface.cpp`, `most` |
| Fluxes in time (Grabowski et al. 2006, A.1 and A.2) or constant (`lba_flx_const`) | sfcphys.F | `lba_fluxes` |
| Nudging of the mean u, v and theta, besides vapour (`do_lsnudge`) | solve1.F | `driver/cm1k_nudging.cpp` |
| Arc tangent as in glibc, on every device | | `libm::atan` (single: all positive floats compared) |

The case is started with `scripts/deepening/make_lba.sh <clone of cm1-ucla> <dir> const|diurnal`. `les_LBA` names a grid file that is not in the repository;
`scripts/deepening/levels.py` makes one from the description in its namelist: 50 m up to 15 km, 360 levels up to 22 km.

## Same bits as the Fortran?

`oracle/run/lba_ref.sh`, one rank, fixed step, `cm1k_validate --tol 0`:

| Run | Compared | Single | Double |
|---|---|---|---|
| 32 x 32 x 360, constant fluxes, 12 steps | start; steps 1, 2, 3, 12 part by part; free run | identical | |
| 32 x 32 x 360, fluxes in time, 6 steps | start; steps 1, 2, 6 part by part; free run | identical | identical |
| 32 x 32 x 95, 250 m, four times the constant fluxes, 1,020 steps (85 min) | steps 450, 600, 750, 900, 1020 part by part; free run from the start to 449, 600, 900, 1020 | identical | identical |

The last run has updraughts of 12 m/s, 3.6 g/kg of rain water and the first graupel. The two precisions are different storms by then, each equal to its own reference.

**GPU:** on Frontier (MI250X, single precision, job 6225249) the run with fluxes in time and the run of 1,020 steps have the state checksums of the CPU at their
last steps. `lba_tests`, `shells_tests`, `time_varying_tests` and `sgs_tests` pass there on 1 to 4 GPUs. Double precision has not run on a GPU.

## Full-size runs against Khairoutdinov and Randall (2006)

Frontier job 6225493 (build `c3d5989`, single precision): three runs in one job of 10 nodes and 43 minutes, 7.1 node-hours, no restarts. All start at 07:30 local time.

| Run | Columns, spacing | Fluxes | Hours | GPUs | Steps | s per step | Mean step (s) | Largest w (m/s) |
|---|---|---|---|---|---|---|---|---|
| `kr06` | 1536 x 1536, 100 m | in time | 6 | 64 | 5683 | 0.300 | 3.80 | 25.1 |
| `kr06_250` | 616 x 616, 250 m | in time | 6 | 8 | 5180 | 0.350 | 4.17 | 30.9 |
| `boeing` | 512 x 512, 100 m | constant | 8 | 8 | 8109 | 0.276 | 3.55 | 24.5 |

![Cloud, rain and cloud tops of the three runs](img/20_lba.png)

Local time. Dotted lines: stages in the paper; dot: its cloud tops at 13:30. Last panel: cloud top (solid) and highest cloud (dashed, to be compared with the dot).

| | Paper (100 m) | `kr06` | `kr06_250` |
|---|---|---|---|
| First cloud | about 09:30 | 08:47 | 09:05 |
| First light rain (here: 0.001 mm/h) | shortly after 10:30 | 10:50 | 10:52 |
| Rain spins up (here: 0.1 mm/h) | about 11:30 | 11:54 | 11:26 |
| Highest cloud at 11:30 | 4 to 5 km | 6.0 km | 6.9 km |
| Highest cloud at 12:30 | "as high as 12 km" | 8.1 km | 11.1 km |
| Highest cloud at 13:30 | "as high as 12 km" | 12.0 km | 14.7 km |
| Cloud top (0.1% of the area) at 11:30, 12:30, 13:30 | not given | 5.1, 6.5, 9.5 km | 6.0, 10.0, 13.5 km |
| Rain, mean of 13:00 to 13:30 | not in the text | 0.56 mm/h | 0.70 mm/h |

The paper's heights are maximum cloud tops, so they compare with our highest cloud (a few points of the domain, more than 1e-5 kg/kg of water or ice), not with our cloud top, the highest level
with cloud over at least 0.1% of the area. The paper gives no threshold for cloud, and its stages in words, so the times compare to about a quarter of an hour at best.

- **`kr06` is late.** Its highest cloud is above the paper's at 11:30, stays between 6 and 8 km until 12:30, and is at the paper's 12 km only at 13:30; a second realization ends at 10.3 km (below).
- **The coarser run deepens faster.** The paper finds the same tendency: deeper clouds in its 250 m run than at 100 m. The difference here, 3 km in the highest cloud at 13:30, is one run of each.
- `boeing` rains from 09:36 and reaches 11.9 km at 15:30. It was not compared with Böing et al.

There are no non-finite values in the statistics of the three runs (3-D snapshots not scanned), and the error in dry mass is at most 8e-8 of the total.
Tables every 30 minutes and the figure: `scripts/deepening/lba_analysis.py`. Statistics and the last restart file of each run are kept on Frontier (`F/deepening/runs`); the 3-D snapshots, with the 2-D maps in them, were deleted on 24 December.

## Why are the clouds later than in the paper?

Frontier job 6226684 (build `54ac3c9`, single precision), eight runs of 6 h at 100 m. Each differs from `kr06` in one setting. 35 minutes on 36 nodes, 20.9 node-hours, no restarts. `s_` runs have 512 x 512 columns (51 km) instead of 1536 x 1536.

| Run | Change | Rain above 0.1 mm/h | Highest cloud (km) at 11:30, 12:30, 13:30 | Cloud top (km) at 12:30, 13:30 | Rain by 13:30 (mm) |
|---|---|---|---|---|---|
| Paper | | about 11:30, in words | 4 to 5, 12, 12 | | |
| `kr06` | | 11:54 | 6.0, 8.1, 12.0 | 6.5, 9.5 | 0.63 |
| `kr06_seed2` | other noise | 11:55 | 6.1, 8.1, 10.3 | 6.6, 9.2 | 0.61 |
| `kr06_cool` | the radiative cooling of the case | 11:44 | 5.9, 8.4, 10.5 | 6.8, 9.5 | 0.71 |
| `kr06_nonudge` | no nudging of the wind | 11:55 | 6.0, 8.1, 11.5 | 6.5, 9.9 | 0.65 |
| `kr06_lowdrag` | friction velocity 0.01 instead of 0.25 m/s | 11:54 | 5.9, 7.8, 10.3 | 6.6, 9.4 | 0.65 |
| `s_ctl` | 51 km | 11:53 | 5.0, 7.1, 9.7 | 6.5, 9.3 | 0.66 |
| `s_seed2` | 51 km, other noise | 11:56 | 5.5, 6.9, 10.4 | 6.6, 10.0 | 0.62 |
| `s_cool` | 51 km, cooling | 11:50 | 5.3, 6.9, 8.7 | 6.3, 8.2 | 0.69 |
| `s_nonudge` | 51 km, no nudging | 11:57 | 5.3, 7.2, 9.4 | 6.1, 8.7 | 0.63 |

- **None of the changes gives deep clouds at 12:30.** The five large runs have their highest cloud between 7.8 and 8.4 km then, against 12 km.
- **The height at 13:30 is partly chance.** Two runs that differ only in the noise end at 12.0 and 10.3 km. In `kr06` 432 columns, 0.02% of the area in two groups, reach within 1 km of the highest cloud.
  With two realizations, differences of 1 to 2 km at that time say nothing about a setting.
- **The cooling brings the rain forward by about 10 minutes** and gives 0.71 mm by 13:30 against 0.61 and 0.63 mm. At 51 km the shift is 3 to 6 minutes and the gain is hardly above the difference between two realizations. It explains a small part of the delay in the rain.
- **The small domain has the same mean rain and nearly the same cloud top, but a lower highest cloud**, up to 13:00 and mostly at 13:30 too: it has a ninth of the area to find its tallest cloud in. Comparisons with the paper's maximum need the full domain.
- **The threshold for cloud does not matter:** with 1e-4 instead of 1e-5 kg/kg, or with rain, snow and graupel counted, the highest cloud of `kr06` changes by 0.05 km at most.

What is left: microphysics, sub-grid mixing and numerics, the vertical grid (the paper has 100 m in most of the troposphere, we have 50 m), and the noise, which the
[case description](https://www2.mmm.ucar.edu/gcss-wg4/gcss/case4.html) repeats every 15 minutes and adds to the surface fluxes. That 250 m gives 11.1 km at 12:30 points to entrainment, which
depends on the grid and the mixing; this is a guess, not a test. The paper's numbers were read through a text extraction of the PDF, not measured from its figures.

**The cooling** is a new option, `do_radheat_tv` ([STATE.md](../STATE.md)), not in CM1: a tendency of temperature from a file, divided by the Exner function of the base state. `scripts/deepening/radheat.py` writes the
file from the table of the case description (`lba_radiation.txt`, every 10 minutes, up to 22.7 km). The description does not say whether the table is for temperature or potential temperature; we take temperature.
In the statistics it counts as large-scale forcing, not as radiation. Tests: the profile in time, the tendency it adds, any number of ranks, restart; in single and double precision on a CPU,
and `lba_tests`, `shells_tests` and `time_varying_tests` on 1 to 4 GPUs of Frontier (before the test of the added tendency was written). Reviewed by codex: nothing that affects these runs. In `s_cool` the air at 11 and 12 km, above most clouds,
is 0.17 and 0.14 K colder than in `s_ctl` at the end, as prescribed.

## Why are the clouds later than in the paper?

Frontier job 6226684 (build `54ac3c9`, single precision), eight runs of 6 h at 100 m. Each differs from `kr06` in one setting. 35 minutes on 36 nodes, 20.9 node-hours, no restarts. `s_` runs have 512 x 512 columns (51 km) instead of 1536 x 1536.

| Run | Change | Rain above 0.1 mm/h | Highest cloud (km) at 11:30, 12:30, 13:30 | Cloud top (km) at 12:30, 13:30 | Rain by 13:30 (mm) |
|---|---|---|---|---|---|
| Paper | | about 11:30, in words | 4 to 5, 12, 12 | | |
| `kr06` | | 11:54 | 6.0, 8.1, 12.0 | 6.5, 9.5 | 0.63 |
| `kr06_seed2` | other noise | 11:55 | 6.1, 8.1, 10.3 | 6.6, 9.2 | 0.61 |
| `kr06_cool` | the radiative cooling of the case | 11:44 | 5.9, 8.4, 10.5 | 6.8, 9.5 | 0.71 |
| `kr06_nonudge` | no nudging of the wind | 11:55 | 6.0, 8.1, 11.5 | 6.5, 9.9 | 0.65 |
| `kr06_lowdrag` | friction velocity 0.01 instead of 0.25 m/s | 11:54 | 5.9, 7.8, 10.3 | 6.6, 9.4 | 0.65 |
| `s_ctl` | 51 km | 11:53 | 5.0, 7.1, 9.7 | 6.5, 9.3 | 0.66 |
| `s_seed2` | 51 km, other noise | 11:56 | 5.5, 6.9, 10.4 | 6.6, 10.0 | 0.62 |
| `s_cool` | 51 km, cooling | 11:50 | 5.3, 6.9, 8.7 | 6.3, 8.2 | 0.69 |
| `s_nonudge` | 51 km, no nudging | 11:57 | 5.3, 7.2, 9.4 | 6.1, 8.7 | 0.63 |

- **None of the changes gives deep clouds at 12:30.** The five large runs have their highest cloud between 7.8 and 8.4 km then, against 12 km.
- **The height at 13:30 is partly chance.** Two runs that differ only in the noise end at 12.0 and 10.3 km. In `kr06` 432 columns, 0.02% of the area in two groups, reach within 1 km of the highest cloud.
  With two realizations, differences of 1 to 2 km at that time say nothing about a setting.
- **The cooling brings the rain forward by about 10 minutes** and gives 0.71 mm by 13:30 against 0.61 and 0.63 mm. At 51 km the shift is 3 to 6 minutes and the gain is hardly above the difference between two realizations. It explains a small part of the delay in the rain.
- **The small domain has the same mean rain and nearly the same cloud top, but a lower highest cloud**, up to 13:00 and mostly at 13:30 too: it has a ninth of the area to find its tallest cloud in. Comparisons with the paper's maximum need the full domain.
- **The threshold for cloud does not matter:** with 1e-4 instead of 1e-5 kg/kg, or with rain, snow and graupel counted, the highest cloud of `kr06` changes by 0.05 km at most.

What is left: microphysics, sub-grid mixing and numerics, the vertical grid (the paper has 100 m in most of the troposphere, we have 50 m), and the noise, which the
[case description](https://www2.mmm.ucar.edu/gcss-wg4/gcss/case4.html) repeats every 15 minutes and adds to the surface fluxes. That 250 m gives 11.1 km at 12:30 points to entrainment, which
depends on the grid and the mixing; this is a guess, not a test. The paper's numbers were read through a text extraction of the PDF, not measured from its figures.

**The cooling** is a new option, `do_radheat_tv` ([STATE.md](../STATE.md)), not in CM1: a tendency of temperature from a file, divided by the Exner function of the base state. `scripts/deepening/radheat.py` writes the
file from the table of the case description (`lba_radiation.txt`, every 10 minutes, up to 22.7 km). The description does not say whether the table is for temperature or potential temperature; we take temperature.
In the statistics it counts as large-scale forcing, not as radiation. Tests: the profile in time, the tendency it adds, any number of ranks, restart; in single and double precision on a CPU,
and `lba_tests`, `shells_tests` and `time_varying_tests` on 1 to 4 GPUs of Frontier (before the test of the added tendency was written). Reviewed by codex: nothing that affects these runs. In `s_cool` the air at 11 and 12 km, above most clouds,
is 0.17 and 0.14 K colder than in `s_ctl` at the end, as prescribed.

## Fluxes from a file: `do_sfcflux_tv`, not in CM1

`sfcflux_tv.dat` gives the sensible and latent heat flux in time ([MAGPIE.md](../MAGPIE.md)). With `sfcmodel = 5` the friction velocity is the solution of
u* = k U/(ln(z/z0) - psi_m(z/L)), found by bisection (`surface/cm1k_similarity.hpp`). In stable air the equation has two solutions, and the larger one is taken; if there
is none, the smallest u* for which the wind profile exists. That air then has more drag than its wind gives. LBA in the Fortran has a constant friction velocity (0.25 m/s) instead.

## Tests

`tests/driver/lba_tests.cpp`, 1 to 4 ranks, single and double: options that are read or refused, the flux formulas, fluxes at the surface, similarity theory with
the fluxes of a file, nudging tendencies against the formula, the same bits on any number of ranks and after a restart.

Review by codex and agy (24 December, on the diff alone, without the private Fortran): no error that affects LBA. Found and repaired in `do_sfcflux_tv`: a friction velocity
too small in light wind over a warm surface, an air-surface difference of hundreds of kelvin in light wind and stable air, a roughness length above the lowest level,
`isfcflx = 0` accepted; elsewhere: LBA without a surface model accepted, theta nudging with `irdamp = 1` (CM1 makes it 2), and the nudging file missing among the settings
that a restart compares. The Frontier tests above are from before these repairs; the LBA code path is unchanged.

## Differences and open points

1. Nudging of u or v is refused with `lspgrad /= 0`: CM1 then moves the geostrophic wind as well (solve3.F), which cm1k does not.
2. Radiation is refused with `lu0 = 13`: cm1k's radiation has the albedo and emissivity of water. `les_LBA` has no radiation.
3. Grabowski et al. and Khairoutdinov and Randall prescribe a radiative cooling; `les_LBA` has none (`do_radheat_tv` adds it).
4. `cm1most` computes no temperature and vapour at 2 m: `t2`, `qv2` and `th2` are left out of the files with `sfcmodel = 5`.
5. The Fortran itself stops at its restart file in double precision ("Write exceeds length of DIRECT access record"), after the last dump. No effect on the comparison.

GoAmazon (Tian and Zhang 2025) was looked at for the same port and dropped: the public forcing of its double-pulse case has no large-scale moisture tendency, because the
table was printed with six decimals.
