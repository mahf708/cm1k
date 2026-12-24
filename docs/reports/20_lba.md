# Deep convection over land: LBA, `testcase = 20` (24 Dec 2026)

The morning of 23 February 1999 in Rondônia, from shallow to deep convection in six hours (Grabowski et al. 2006,
[10.1256/qj.04.147](https://doi.org/10.1256/qj.04.147); Khairoutdinov and Randall 2006, [10.1175/JAS3810.1](https://doi.org/10.1175/JAS3810.1); constant fluxes: Böing et al. 2012,
[10.1175/JAS-D-11-0317.1](https://doi.org/10.1175/JAS-D-11-0317.1)). The Fortran is `mchinita/cm1-ucla` `a80574e` (private), case `les_LBA`.

**Verdict:** cm1k has the same bits as the Fortran on a CPU, in single and double precision, also in rain and graupel,
and Frontier's GPUs have the bits of the CPU in single precision. The full-size runs are on their way.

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
3. Grabowski et al. and Khairoutdinov and Randall prescribe a radiative cooling; `les_LBA` has none, and nudges the wind.
4. `cm1most` computes no temperature and vapour at 2 m: `t2`, `qv2` and `th2` are left out of the files with `sfcmodel = 5`.
5. The Fortran itself stops at its restart file in double precision ("Write exceeds length of DIRECT access record"), after the last dump. No effect on the comparison.

GoAmazon (Tian and Zhang 2025) was looked at for the same port and dropped: the public forcing of its double-pulse case has no large-scale moisture tendency, because the
table was printed with six decimals.
