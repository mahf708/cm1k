# Fortran seed ensembles: BOMEX 6 h and RICO 24 h (19 Dec 2026)

The reference for the statistical tests: how much the original model differs from
itself when only the random initial perturbation changes. No C++ result is in this
report.

## BOMEX

![BOMEX ensemble](img/00_bomex_ensemble.png)

*Look at the middle row. It shows each run minus the ensemble mean; the dark lines
are two standard deviations. A C++ run should mostly stay between them. The orange
run (stock random numbers) does, except for TKE in the lowest 200 m. Grey in the
bottom row marks the averaging window.*

| Mean over hours 3-6 | Ensemble mean | Standard deviation | Lowest to highest | Stock random numbers |
|---|---|---|---|---|
| Cloud cover (%) | 9.56 | 0.38 | 8.91 to 10.57 | 8.77 |
| Liquid water path (g/m²) | 6.63 | 0.35 | 5.70 to 7.62 | 5.95 |
| Highest cloud fraction at one level (%) | 5.69 | 0.22 | 5.25 to 6.30 | 5.29 |
| Highest total TKE (m²/s²) | 0.440 | 0.009 | 0.419 to 0.456 | **0.479** |

Origin: computed by `oracle/ensemble_stats.py` from `cm1out_diag.nc` (variables
`qcfrac_col`, `lwp`, `frac_c`, `tke_res_zf + tke_sgs`, every 60 s) of 48 runs,
`bomex_m01` to `bomex_m48`. The stock run is not in the mean or the spread.
BOMEX makes almost no rain (domain mean below 1e-5 mm in 6 h).

### The run with the stock random numbers is unusual

Its near-surface TKE is 4.8 standard deviations above the mean, and its cloud cover
is below all 48 members. This was followed up, because a C++ run started from CM1's
own random numbers may meet the same thing.

- **Which part:** the variance of `u` at 20 m, from hour 4 on: 0.331 m²/s² against
  0.257 ± 0.015 (highest member 0.293). Variance of `v` and `w` is normal.
- **No fault found in the noise:** the initial noise of the stock run and of members 1 to 8
  has the same amplitude, no correlation between neighbouring points and none between members.
- **Small changes usually remove it:** eight more runs with the stock numbers and a slightly
  different first time step (`dtl` 2.90 to 3.10 s) end between 0.5 standard deviations
  below and 3.8 above the mean; seven of the eight are within 1.4.
- **What it looks like** (hours 4 to 6, 20 Dec): the variance of `u` is 0.377, 0.305 and 0.201 m²/s² at 20, 100 and 200 m,
  against 0.270 ± 0.022, 0.212 ± 0.014 and 0.149 ± 0.009 in the members. About three quarters of the excess at 20 m is in
  waves longer than 0.4 of the domain (0.162 against 0.081 ± 0.019). The largest part is one wave across the domain in y and
  none in x (0.031 against 0.010 ± 0.006): streaks along the wind as wide as the box. They are a state of the flow in a small
  periodic domain, not a fault of the random numbers.
- **How often (not known):** One of those eight runs is above 3.5 standard
  deviations and none of the 48 members is, too few to tell whether the stock noise
  makes it more likely (Fisher test without the run that started the question, p = 0.14).

## RICO

![RICO ensemble](img/00_rico_ensemble.png)

*Middle row as above. In the bottom row, rain comes in short bursts, so a single run
can be far from the mean at any one time without being wrong.*

| | Ensemble mean | Standard deviation | Lowest to highest | Stock random numbers |
|---|---|---|---|---|
| Cloud cover, hours 20-24 (%) | 15.4 | 0.32 | 14.9 to 16.0 | 15.8 |
| Liquid water path, cloud + rain (g/m²) | 20.0 | 0.92 | 18.9 to 22.7 | 21.4 |
| Rain water path (g/m²) | 1.46 | 0.40 | 0.93 to 2.66 | 1.69 |
| Surface rain, hours 20-24 (mm/day) | 0.067 | 0.028 | 0.029 to 0.144 | 0.074 |
| Surface rain, total of 24 h (mm) | 0.022 | 0.006 | 0.014 to 0.035 | 0.019 |
| Rain starts: 0.01 mm has fallen (h) | 19.9 | 1.7 | 16.2 to 22.9 | 22.6 |
| Rain starts: first 10-min mean of 0.1 mm/day (h) | 15.7 | 3.2 | 8.8 to 19.1 | 19.2 |
| Highest total TKE (m²/s²) | 0.519 | 0.008 | 0.507 to 0.533 | 0.511 |

Origin: as for BOMEX, from 16 runs, `rico_m01` to `rico_m16`; surface rain from the
accumulated variable `rain`, rain water path from `rwp`. All are domain means. Both
definitions of the start of rain are my choice; neither is from the papers.

## What was run

- **Model:** cm1-ucla `78c10fc`, GNU 14.3, single precision, no dump code, 64 ranks.
  Seed hook in a separate copy of the source (`oracle/README.md`, "Seed ensembles").
- **Namelists:** stock `les_ShallowCu` and `les_ShallowCuPrecip`: adaptive time step,
  output every 3600 s, statistics and diagnostics every 60 s. Only `ppnode` was changed
  (36 to 64, to fit the rank count).
- **Windows:** BOMEX hours 3-6. RICO hours 20-24, my choice.
- **Cost:** a BOMEX run takes 2.3 min and a RICO run 47 min (measured), two runs per node.
  All runs, including the checks: 9.3 node-hours (from the pool's log).

## Checks

| Check | Result |
|---|---|
| Hook unset against the unmodified model, whole run | BOMEX and RICO: every variable in all output, diagnostics, statistics and restart files identical |
| Run stopped and resumed against the same member uninterrupted | All fields, diagnostics and restarts identical. Three values in `cm1out_stats.nc` at the restart (`cflmax`, `dt`, `pratemax`) differ: the model does not save them |

## Using this for a C++ run

`python3 oracle/ensemble_stats.py <case> OUT.nc <members> --check cm1k=DIR` compares
it and prints the share of levels outside the 95 % range.

- **One run is a weak test.** If the scatter were Gaussian, a correct run would be outside
  at 5 % of the levels on average. But cloud and rain are skewed and neighbouring levels
  move together: the worst member of the ensemble itself is outside at 16 to 73 % of the
  levels, depending on the variable. Compare with the printed leave-one-out numbers.
- **"Bad levels" must be 0:** missing values, or a value where all members agree on another
  (such as cloud where no member has any). Different levels or output times stop the script.
- **Better: run several C++ seeds** and compare the two ensemble means. With 8 C++
  runs against these, a shift in the mean of about one standard deviation can be seen (estimate).
  `cm1k_run --member N` gives member N its random numbers.
- **Do not use the stock seed alone for BOMEX** (see above).
- **Rain** varies by a factor of 5 between members, so RICO rain can only show large errors.

## Open problems

- How often the streaks that fill the domain occur in BOMEX. A larger domain should not have them (not tested).
- The comparison with the published intercomparisons is in [report 08](08_bomex_rico.md).

Files: `docs/LOCATIONS.md`, "Seed ensembles".


## Acceptance criterion (decided 20 Dec 2026)

The 3σ check: a run lies within the Fortran ensemble mean ± 3σ at every profile level
and in every time-series metric in this report. Most Fortran runs fail it against the
rest of their own ensemble: 19 of 48 pass for BOMEX and 2 of 16 for RICO. So Naser
changed the first version ("every C++ member must pass") to: independent C++ members, at
least 5, pass about as often as Fortran members do, and the state matches the Fortran
bit for bit. A run on the stock seed alone is not enough, because that seed is itself an
outlier for BOMEX.
