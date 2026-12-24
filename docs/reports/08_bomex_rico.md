# Full BOMEX (6 h) and RICO (24 h): cm1k against the Fortran (19 Dec 2026)

![cm1k and Fortran, BOMEX and RICO](img/08_bomex_rico.png)

*The orange line (cm1k on one A100) lies on the thick blue line (Fortran with the
same random numbers) in every panel: that is the result. Grey shows the range of
Fortran runs with other random numbers. Light grey in the time series marks the
averaging window.*

**Verdict: BOMEX and RICO passed (tests 2, 3 and 4 of the brief).** With the original namelists,
cm1k gives the same bits as the Fortran wherever the full state was compared, and the
same 60-second statistics, to rounding, for all 6 hours of BOMEX and all 24 hours of
RICO. So cm1k is inside the Fortran's spread exactly as much as the Fortran itself.

## Numbers

Means over hours 3-6 (BOMEX) and 20-24 (RICO).

| | cm1k, A100 | Fortran, same random numbers | Fortran, other random numbers: mean ± sd (lowest to highest) | Published models |
|---|---|---|---|---|
| **BOMEX** | | | 48 runs | Siebesma et al. 2003, 10 models |
| Cloud cover (%) | 8.77 | 8.77 | 9.56 ± 0.38 (8.91 to 10.57) | 8 to 17, mean 13 |
| Liquid water path (g/m²) | 5.95 | 5.95 | 6.63 ± 0.35 (5.70 to 7.62) | about 5 to 11 (mean curve, read from Fig. 2) |
| Highest cloud fraction at one level (%) | 5.29 | 5.29 | 5.69 ± 0.22 (5.25 to 6.30) | about 6 |
| Highest total TKE (m²/s²) | 0.480 | 0.479 | 0.440 ± 0.009 (0.419 to 0.456) | not given |
| **RICO** | | | 16 runs | vanZanten et al. 2011, precipitating runs |
| Cloud cover (%) | 15.8 | 15.8 | 15.4 ± 0.3 (14.9 to 16.0) | 9 to 38, mean 19 |
| Liquid water path, cloud + rain (g/m²) | 21.4 | 21.4 | 20.0 ± 0.9 (18.9 to 22.7) | 4.8 to 47.7, mean 19.4 |
| Rain water path (g/m²) | 1.69 | 1.69 | 1.46 ± 0.40 (0.93 to 2.66) | 0.1 to 20.6, mean 3.8 |
| Surface rain (mm/day) | 0.074 | 0.074 | 0.067 ± 0.028 (0.029 to 0.144) | 0 to 1.1 (Table 3: 0 to 31 W/m²) |
| Rain starts (h): 0.01 mm has fallen | 22.6 | 22.6 | 19.9 ± 1.7 (16.2 to 22.9) | not given |

Note of 24 Dec 2026: these BOMEX runs, Fortran and cm1k, have less radiative cooling than the published case. CM1 lets the -2 K/day fall to 0 between 1500 and 2100 m;
Siebesma et al. (2003, Table B1) end it at 3000 m, which gives 25% more cooling in the column. `fix_bomex_cooling = 1` in cm1k has the published profile.
It does not matter for cm1k against the Fortran, but it may for the last column of the BOMEX rows.

Origin: computed by `oracle/ensemble_stats.py` from `cm1out_diag.nc` (every 60 s;
`qcfrac_col`, `lwp`, `qcfrac`, `tke_res_zf + tke_sgs`, `rwp`, `rain`). Runs: `W/cases/runs/gpu_a/full_*_sp`
and `W/runs/ens/` ([report 00](00_fortran_ensembles.md)); W is in [LOCATIONS.md](../LOCATIONS.md).
The BOMEX run with the stock random numbers has low cloud cover and high near-surface
TKE in the Fortran too; report 00 discusses it. The RICO ranges of vanZanten's Fig. 3 are the
lowest and highest values in time, not of 4-hour means.

## Step by step

All arrays of the state, from t = 0, with the adaptive time step.

| Case | Run on | Steps compared | Result |
|---|---|---|---|
| BOMEX, single | 1 CPU rank | 1, 10, 100 | same bits |
| BOMEX, single | 1 and 4 A100 | 1, 10, 100, 1000, 4000 (1 A100 also 300, 2000, 3000) | same bits |
| BOMEX, single | 16 CPU ranks | 1, 10, 100, 300, 1000, 2000, 3000, 4000 | same bits |
| RICO, single | 1 and 16 CPU ranks, 1 A100 | 1, 10, 100 (16 ranks and A100 also 300, 1000) | same bits |
| BOMEX, double | 1 and 16 CPU ranks | 1, 10, 100 (16 ranks also 300, 1000, 2000, 3000, 4000) | same bits as the Fortran with an exact dry-mass sum |
| RICO, double | 16 and 64 CPU ranks | 1, 10, 100, 300 (64 ranks also 1000, 2000) | same bits as the Fortran with an exact dry-mass sum |
| RICO with RRTMG radiation every 45 s, single | 64 CPU ranks, 1 A100 | 1, 2, 10, 100, 300, 600 | same bits |
| RICO with RRTMG radiation every 45 s, double | 64 CPU ranks | 1, 2, 10, 100, 300, 600 | same bits as the Fortran with an exact dry-mass sum |

Against the unmodified Fortran, double precision starts with round-off differences in
the dry-mass sum ([report 01](01_dynamics_core.md)), which turbulence amplifies to
about 1 % at step 1000. On A100, double precision had round-off differences too; it has the bits of the exact-sum
Fortran since 20 Dec ([report 12](12_audit.md)).

## Seed ensembles

- **Single precision:** 12 BOMEX and 8 RICO members with the Fortran members' random
  numbers (`cm1k_run --member N`). Every one follows its Fortran partner to rounding for the
  whole run. In the 108 + 185 variables that both write, the largest relative
  difference is 6e-5, in third moments (rounding of averages). One exception: `zwspavgmax`,
  the height of the highest mean wind, picks another level when two levels are equal to rounding.
  (`oracle/compare_runs.py`. Its first version skipped numbers above 9e5 and missing values. Repeated on 20 Dec with all of them: the same
  maximum. In these older cm1k files `dissten`, `epst` and `nm` hold 0 at the lowest and highest level, where CM1 says missing; current ones say missing too.)
- Four resolved-TKE variables differ by 1 to 2 % on purpose: CM1 averages the velocities
  of the last two steps there, cm1k does not ([report 06](06_io.md)).
- **Double precision, BOMEX, 24 members:** these are independent of the Fortran's runs, so
  they test the statistics. Cloud cover, liquid water path and peak cloud fraction
  agree with the 48 Fortran runs (t-tests, p = 0.13, 0.67, 0.27). The highest total TKE is
  1.2 % higher (0.445 against 0.440 m²/s², p = 0.03); a tenth of that is the other definition of
  resolved TKE, above. Of four quantities tested, one at p = 0.03 may be chance.
- **It was chance (20 Dec).** With 72 more members in double and 48 more in single precision, all cm1k, the difference in the highest total TKE is
  +0.2 ± 0.8 % (96 against 60 members, p = 0.6), and the 72 new ones alone differ by -0.01 %. Members cannot be compared in pairs, because the
  random numbers are drawn in the model's precision. Of eight quantities, cloud cover differs most: +1.5 ± 1.4 % (p = 0.04), which is not unusual for the largest of eight.

- **Double precision, RICO, 16 members:** no difference from the 16 Fortran runs in cloud cover,
  liquid water path, rain water path, rain rate, start of rain, peak cloud fraction and peak TKE
  (t-tests, p = 0.33 to 0.96).

## The 3σ check

The criterion in [PLAN.md](../PLAN.md): independent cm1k members pass the 3σ check about as often as
Fortran members do. The check: within the Fortran mean ± 3σ at every profile level and in every
time-series metric. Checked by `oracle/three_sigma.py` for ten
profiles (below 2.5 km in BOMEX, 3.5 km in RICO) and the means over the window.

| Members | Pass | The same test for each Fortran member against the other Fortran members |
|---|---|---|
| BOMEX, cm1k single (follow Fortran members 1 to 12) | 5 of 12 | 19 of 48 pass |
| BOMEX, cm1k double (independent) | 7 of 24 | 19 of 48 pass |
| RICO, cm1k single (follow Fortran members 1 to 8) | 6 of 8 | 2 of 16 pass |
| RICO, cm1k double (independent) | 4 of 16 | 2 of 16 pass |

- Most members, of cm1k and of the Fortran, leave the range somewhere, usually at a few levels near
  the inversion. The test has over 600 values per member, many of them not normally
  distributed (cloud and rain near cloud top), so a correct run often fails.
- The single-precision members are easier to pass than the last column suggests: their
  Fortran partner is part of the mean and σ.
- The independent double-precision members pass about as often as Fortran members do:
  BOMEX 29 % against 40 % (Fisher test, p = 0.44), RICO 25 % against 12 % (p = 0.65).
- Corrected on 20 Dec: codex found that the script passed a level where no Fortran member has cloud and a cm1k member has (or where a value
  is missing). One RICO member has a cloud fraction of 1e-6 at such a level; the table said 5 of 16. The other rows do not change.
- For RICO this check is weak: when only 2 of 16 Fortran members pass, even 0 of 16 would not
  differ significantly. The equal bits and the t-tests above are the stronger evidence. For BOMEX, 24
  members would miss a small difference.

## What was added

- The adaptive time step (`adapt_dt = 1`), the only missing model code. The fixed step
  was used in all earlier tests. Usage: [STATE.md](../STATE.md).
- The random numbers of ensemble members.

Cost on one A100, single precision, with all output: BOMEX 2.6 minutes (4023 steps,
30 ms per step), RICO 21.5 minutes (17870 steps, 62 ms per step).

## Reviews

codex and agy each reviewed the time step. Fixed: a restart or a first step at the limit
of 192 acoustic steps stopped the run; an output interval lost precision in single
precision; a snapshot could get the number of the previous one; a NaN in the eddy
viscosity went unseen; a step longer than an output interval stopped the run. agy also
said that the Courant averages and the diffusion number are one step late; the order in
`cm1.F` and the equal bits show they are not.

## Open

- cm1k has fewer profile variables than CM1 (no budgets). The averages over cloud and
  updraft points came after these runs ([report 06](06_io.md)).
- Both cases have warm clouds only, and their time step is never limited by diffusion.
  That limit is ported but no run here uses it.
- Intervals of 0 or less mean "never" in cm1k and "every step" in CM1.
