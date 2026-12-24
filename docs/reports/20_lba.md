# Deep convection over land: LBA, `testcase = 20` (24 Dec 2026)

The morning of 23 February 1999 in Rondônia, from shallow to deep convection in six hours (Grabowski et al. 2006,
[10.1256/qj.04.147](https://doi.org/10.1256/qj.04.147); Khairoutdinov and Randall 2006, [10.1175/JAS3810.1](https://doi.org/10.1175/JAS3810.1); constant fluxes: Böing et al. 2012,
[10.1175/JAS-D-11-0317.1](https://doi.org/10.1175/JAS-D-11-0317.1)). The Fortran is `mchinita/cm1-ucla` `a80574e` (private), case `les_LBA`.

**Verdict:** cm1k has the same bits as the Fortran on a CPU, in single and double precision, also in rain and graupel,
and Frontier's GPUs have the bits of the CPU in single precision. At full size (154 km, 100 m) the clouds go from shallow to deep, with the stages of Khairoutdinov and Randall
in the right order, but later: the highest cloud is at 8.1 km at 12:30, when the paper has its first tops of 12 km, and reaches 12.0 km at 13:30, the paper's height at the end.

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

- **`kr06` is late, not lower.** Its highest cloud is above the paper's at 11:30, stays between 6 and 8 km until 12:30, and is at the paper's 12 km at 13:30.
- **The coarser run deepens faster.** The paper finds the same tendency: deeper clouds in its 250 m run than at 100 m. The difference here, 3 km in the highest cloud at 13:30, is one run of each.
- **The cause of the delay is being tested** (24 December). Known differences are the missing radiative cooling, the surface drag (the [case description](https://www2.mmm.ucar.edu/gcss-wg4/gcss/case4.html)
  has none), the noise, the microphysics and the sub-grid mixing. The nudged wind is part of the case description (one hour); the paper does not mention it.
- `boeing` rains from 09:36 and reaches 11.9 km at 15:30. It was not compared with Böing et al.

There are no non-finite values in the statistics of the three runs (3-D snapshots not scanned), and the error in dry mass is at most 8e-8 of the total.
Tables every 30 minutes and the figure: `scripts/deepening/lba_analysis.py`. Restart files and snapshots are kept on Frontier (`F/deepening/runs`).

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
3. Grabowski et al. and Khairoutdinov and Randall prescribe a radiative cooling; `les_LBA` has none.
4. `cm1most` computes no temperature and vapour at 2 m: `t2`, `qv2` and `th2` are left out of the files with `sfcmodel = 5`.
5. The Fortran itself stops at its restart file in double precision ("Write exceeds length of DIRECT access record"), after the last dump. No effect on the comparison.

GoAmazon (Tian and Zhang 2025) was looked at for the same port and dropped: the public forcing of its double-pulse case has no large-scale moisture tendency, because the
table was printed with six decimals.
