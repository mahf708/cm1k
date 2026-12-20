# RRTMG radiation

**Result.** RRTMG longwave and shortwave (`radopt = 2`, as MAGPIE uses them) run in
cm1k. In single precision they have the Fortran's bits on CPU and on an A100: for 15
reference calls, with and without ice, by day and night, and in a free run of 390
steps of RICO across sunset. Double precision has the Fortran's bits on CPU; on an
A100 RRTMG differs by at most 2e-11 of the largest value, for equal inputs.

**For the 20 m isotropic grid (8 km top), decide on this before a production run:** CM1's
shortwave loses **7.2% of the sunlight** when the model top is below the 191 hPa
level (about 12 km). cm1k does the same by default, warns, and corrects it with
`rad_full_sun = 1`. See "Flaws of the Fortran".

## Design

- `radiation/cm1k_rrtmg_{lw,sw}`: the two schemes, translated from
  `module_ra_rrtmg_{lw,sw}.F` with the order of every operation kept.
  `cm1k_rrtmg`: both on the columns of a rank. `cm1k_radiation`: the process, that
  is `radiation_driver.F` (sun, cloud fraction, interface values, the conversion of
  the heating) and the schedule.
- It stays with RRTMG, not RRTMGP as in EAMxx, so that it can be compared with the
  reference. The structure is like EAMxx's: a process that gives a separate scheme
  blocks of columns.
- One column needs 99 kB (single) or 190 kB (double) of work space for RICO, much
  more than its share of the model's fields. So RRTMG works through the domain in
  blocks, with memory that exists only during the call: up to 4 GiB
  (`CM1K_RRTMG_SCRATCH_GIB`). If that is not free, the blocks are halved until they
  fit. The results do not depend on the size of the blocks.
- One rank reads the two data files and broadcasts them. All ranks stop if they are
  missing or damaged. The double-precision build promotes the 4-byte files itself.
- The heating, the fluxes and the time of the next call are in the restart file.
- Any other `radopt`, `ptype` other than 5 and a run without a surface model stop
  with an error. The surface is ocean: emissivity 0.98, albedo 0.08.

## Against the Fortran

RRTMG alone, on the Fortran's inputs; 31 output fields per call. "Identical" means all bits.

| Case | Calls | What | SP, CPU | SP, A100 | DP, CPU | DP, A100: largest relative difference |
|---|---|---|---|---|---|---|
| RICO, 13 to 17 h UTC | 3 | clear, cloudy near noon | identical | identical | identical | 2.3e-11 |
| RICO, from 19 h UTC | 3 | clear by day, cloudy at night | identical | identical | identical | 5.1e-13 |
| RICO, from 21 h UTC | 4 | start, sunset | identical | identical | identical | 5.7e-13 |
| SS11 | 2 | stratocumulus, background from the sounding | identical | identical | identical | 1.1e-11 |
| Supercell | 3 | ice, snow, graupel, deep cloud | identical | identical | identical | 3.7e-13 |

In the time step (`cm1k_validate`: `rad` checks the sun, the inputs, the heating and the
fluxes of a call from the model's state; `stages` every part of a step; `run` a free run):

| Case | Check | SP, CPU | SP, A100 | DP, CPU | DP, A100 |
|---|---|---|---|---|---|
| RICO sunset | `rad 0 360 372 384` | identical | identical | identical | see below |
| RICO sunset | `stages 1 361 373 385` | identical | identical | 3 of 468 fields differ in the last bit; a free run through these steps is identical if the Fortran sums the dry mass exactly ([report 12](12_audit.md)) | below 2e-10 |
| Supercell with ice | `rad 300 600 900` | identical | identical | identical | see below |
| Supercell with ice | `stages 301 601 901` | identical | identical | identical | below 2e-10 |
| RICO sunset | `run`, 384 steps (64 CPU ranks, 4 A100s) | identical | identical | identical for 390 steps, if the Fortran has `exact_mass.patch` | not bitwise comparable |

**Double precision on the A100** had its own exponential and power functions when this table was made. (With glibc's, all
114 comparisons of a 600-step run with radiation have the Fortran's bits, [report 12](12_audit.md).) The
cloud fraction jumps where the humidity reaches saturation: there, a change in the
last bit turns 1 into 0.99. This happened at about 1500 points of the RICO steps and
changes the heating there by up to 0.5%. `rad` therefore reports a failure in this
build. RRTMG itself agrees to 2e-11 on equal inputs.

**Without `exact_mass.patch`** the double-precision run leaves the Fortran's. Its dry-mass
sum differs in the last bit, and the random cloud sampling takes its seed from the
last digits of the pressure, so the radiation of cloudy columns then differs by
whole samples.

**Restart** (RICO sunset, from step 365 to 390 with two radiation calls in between):
identical on 16 and 5 ranks after 32 CPU ranks, and on 1 and 3 after 4 A100s, in both
precisions (120 arrays).

## Cost

One A100, RICO at sunset (256 x 256 columns, 100 levels, 258 longwave layers; three calls by
night, one by day):

| Work space | SP: columns per block | SP: s per call | DP: columns per block | DP: s per call |
|---|---|---|---|---|
| 0.5 GiB | 5 299 | 2.99 | 2 761 | 5.91 |
| 1 GiB | 10 599 | 1.73 | 5 523 | 3.36 |
| 2 GiB | 21 198 | 1.09 | 11 046 | 1.84 |
| 4 GiB (default) | 42 396 | 0.68 | 22 092 | 1.08 |
| 6 GiB | 63 595 | 0.67 | 33 139 | 0.87 |

Cloudy columns by day cost most: 1.7 times the cost of clear columns at night.

- A call costs about as much as five time steps of the rest of the model (0.14 s each in SP).
  With `dtrad = 60` s and a time step below 1 s this adds less than 10%.
- (Report 11 halved the cost after this table.) Each block takes 0.2 s however small it is: one GPU thread computes a whole column, so
  fewer than about 50 000 columns leave the A100 partly idle. A production grid with
  many levels has few columns per GPU, so its cost per column will be higher than
  here. Running the 112 and 140 spectral points in parallel would help and can keep the
  bits. This is not done; measure on the production grid first.
- Cloudy ranks take longer than clear ones. `cm1k_run` prints the mean and the slowest rank.

## Flaws of the Fortran

Kept by default, because the references have them. Reported in
[cm1-ucla issue 2](https://github.com/mchinita/cm1-ucla/issues/2).

1. **Lost sunlight under a low model top.** RRTMG's shortwave gets the sunlight of five of its
   14 bands at the first layer above 96 hPa. CM1 puts one layer between the model top and
   space, centred at half the pressure of the top. If the top is below the 191 hPa level,
   no layer is above 96 hPa and these bands stay dark. In the Fortran's own output
   for RICO the sunlight at the top is 949.7 W/m2 instead of 1023.5 (7.2% less); SS11
   loses the same share; the supercell, with its top at 58 hPa, loses nothing. The 20 m grid with
   an 8 km top is affected. `rad_full_sun = 1` (`cm1k_run --set rad_full_sun=1`, which `cm1k_run` refused until 20 Dec)
   gives these bands their light; then the flux at the top equals the solar constant
   times the cosine of the zenith angle to 2e-5, and runs with a high top do not change.
2. **The start minute does not move the sun.** The hour angle uses `hour` but not `minute` and
   `second`. A start at 21:38 has the sun of 21:00. cm1k warns; start on the hour, or
   shift `ctrlon` by 15 degrees per hour.

3. **Direct beam at sunrise.** `swddni` is divided by the sine of the sun's height without a limit. It is output only.
   `fix_swddni = 1` keeps it below the sunlight that arrives.
4. **Pressure that rises with height near 96 hPa** would read outside the gas tables. cm1k stops with a message instead.

## Tests

`tests/radiation/rrtmg_tests` (CI; 1 to 4 ranks): 64 columns of the references in each
precision, size of the blocks, sunlight at the top, missing and damaged files, the sun, the schedule, refused
options, and seven steps of RICO on several decompositions against one rank.
`rrtmg_check` compares and times whole reference calls. `tools/pack_rrtmg_dump.py` made the small files.

Reviewed by codex and agy. Fixed: the lost sunlight (as an option), the warning about the minute, a read of
one element past the top layer (it could not change the result), state dumps (`--dump` stopped with radiation
on), checks of the background sounding, the size of the blocks (also on GPUs with unified memory, and a 32-bit limit),
the memory fallback, the rank and columns in error messages, the cost of the slowest rank.

## Open

- **Not supported:** a background from `input_sounding` in the time step (SS11 needs it). The scheme has it and is
  tested with it; the process must set it when that initial state is ported.
- **Not tested:** land. (On thousands of GPUs it ran in [report 10](10_scaling.md).)
- **Random numbers in single precision.** McICA seeds its random cloud samples from the fraction of the pressure in Pa. Single precision has few
  such fractions: codex counted 9,088 different seeds in 16,384 columns of RICO (all different in double precision). So some cloudy columns share their
  samples, in CM1 too. **This has no effect that we can measure** (20 Dec). One call with 16,384 columns of RICO by day, seeded as in CM1,
  was compared with 40 calls that give each column its own seed. Error, bias and correlation between neighbouring columns of `olr`
  and `gsw` all lie within the range of the 40 calls (ranks 9 to 34 of 41 in single, 10 to 40 in double precision, where no seeds are shared). `rad_index_seeds = 1`
  selects the seeds by column. It is off by default, because the Fortran cannot follow it.
- If `dtrad` changes at a restart, the next call still comes at the old time.
- **Coarser or alternating columns: not done.** Averaging 2 x 2 or 4 x 4 columns, or computing a part of them per call, changes the physics: it smooths the
  cooling at cloud tops, which drives the turbulence there. It would first need a comparison of cloud statistics. A longer `dtrad` saves the same time without new code;
  it changes the physics too, and is a choice of the namelist. codex and agy both advised against starting with coarser columns.
- Faster: more spectral points in parallel (report 11 does four at a time). (Clear columns no longer compute the clear-sky shortwave twice, report 11.)

## Where

Runs in `W/rad` with `W = /pscratch/sd/m/mahf708/cm1port`: `final3/{cpu,gpu}` (the tables above), `exact/` (double
precision), `couple/rst_{cpu,gpu}` (restart), `cost/` (cost). References: [LOCATIONS.md](../LOCATIONS.md).
