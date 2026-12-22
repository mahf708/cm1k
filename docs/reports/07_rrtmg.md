# RRTMG radiation

**Result.** RRTMG longwave and shortwave (`radopt = 2`, as MAGPIE uses them) run in
cm1k. In single precision they have the Fortran's bits on CPU and on an A100: for 15
reference calls, with and without ice, by day and night, and in a free run of 390
steps of RICO across sunset. Double precision has the Fortran's bits on CPU; on an
A100 RRTMG differs by at most 2e-11 of the largest value, for equal inputs.

**Sunlight under a low model top (decided 21 Dec 2026):** stock CM1's shortwave loses
**7.2% of the sunlight** when the model top is below the 191 hPa level (about 12 km),
as the 20 m grid with an 8 km top has. cm1-ucla corrects it since `e640474` with
`rad_full_sun = 1`, its default, and cm1k does the same with the same bits.
`rad_full_sun = 0` gives stock CM1, and cm1k then warns. See "Flaws of the Fortran" and
"What the corrected sunlight changes".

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

**Against cm1-ucla `e640474`** (21 Dec; `rad_full_sun = 1`, start at 13:30 so that the minute counts; RICO,
`oracle6_sp`): `rad 12` and `stages 13` on one rank are identical on CPU and on an A100 (46 and 118 fields), and a free
run of 2980 steps through the day on 64 CPU ranks is identical at steps 2, 13, 2880, 2881, 2890, 2976, 2977 and 2980
(152 fields). The older references, from `78c10fc`, still pass: `cm1k_validate` reads them with `rad_full_sun = 0`.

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

Reported in [cm1-ucla issue 2](https://github.com/mchinita/cm1-ucla/issues/2). cm1-ucla `e640474` fixed
the first two, and cm1k follows it; the references made before then have both.

1. **Lost sunlight under a low model top.** RRTMG's shortwave gets the sunlight of five of its
   14 bands at the first layer above 96 hPa. CM1 puts one layer between the model top and
   space, centred at half the pressure of the top. If the top is below the 191 hPa level,
   no layer is above 96 hPa and these bands stay dark. In the Fortran's own output
   for RICO the sunlight at the top is 949.7 W/m2 instead of 1023.5 (7.2% less); SS11
   loses the same share; the supercell, with its top at 58 hPa, loses nothing. The 20 m grid with
   an 8 km top is affected. `rad_full_sun = 1` gives these bands their light; then the flux
   at the top equals the solar constant times the cosine of the zenith angle to 2e-5, and runs
   with a high top do not change. It is the default of cm1-ucla since `e640474` (in `&param11`)
   and of cm1k since 21 Dec; `rad_full_sun = 0` brings the loss back, and cm1k then warns.
2. **The start minute did not move the sun.** Until `e640474` the hour angle used `hour` but not
   `minute` and `second`: a start at 21:38 had the sun of 21:00. Both models now count them.

3. **Direct beam at sunrise: not a defect.** `swddni` is `swddir` divided by the cosine of the zenith angle, and
   `swddir` already has that factor, so `swddni` is the beam on a surface that faces the sun and stays bounded.
   We had read this from the code, not seen it in a run; Maria pointed it out
   ([cm1-ucla 6](https://github.com/mchinita/cm1-ucla/issues/6)). `fix_swddni` was retired on 22 Dec: it is still
   accepted, has no effect and gives a warning.
4. **Pressure that rises with height near 96 hPa** would read outside the gas tables. cm1k stops with a message instead.

## What the corrected sunlight changes

Maria asked for this in [cm1-ucla issue 2](https://github.com/mchinita/cm1-ucla/issues/2). SS11 by day in the Fortran
(cm1-ucla `e640474`; testcase 16 is not in cm1k): 128 x 128 x 300 points at 100 m x 20 m (top 6 km), 6 h from 18 UTC
(about 09:40 local), RRTMG every 60 s, 4 members with `rad_full_sun = 0` and 4 with 1. The members start 0, 2, 4 and
6 minutes later; that is the only difference between them. Means over hours 1 to 6 (hour 0 to 1 is spin-up);
the standard error is that of the difference of two means of 4 members.

| | `rad_full_sun = 0` (stock) | `= 1` | 1 - 0 | s.e. |
|---|---|---|---|---|
| SW down at the top (W/m2) | 1112 | 1198 | +86.4 (+7.8%) | 2.3 |
| Cloud cover | 0.864 | 0.832 | -0.032 | 0.007 |
| LWP (g/m2) | 20.9 | 16.5 | -4.4 (-21%) | 0.2 |
| SW up at the top (W/m2) | 242.4 | 228.1 | -14.4 | 1.1 |
| SW down at the surface (W/m2) | 734.3 | 781.3 | +47.0 | 1.7 |
| SW cloud effect (W/m2) | -135.3 | -113.2 | +22.1 | 1.0 |
| Latent heat flux (W/m2) | 71.5 | 70.7 | -0.8 | 0.03 |
| Sensible heat flux (W/m2) | 7.14 | 7.15 | +0.01 | 0.004 |
| Inversion height (m) | 941.8 | 924.1 | -17.8 | 0.3 |

- The light that comes back is that of bands 16, 17 and 27 to 29, which stock RRTMG puts in at the first layer above
  96 hPa. A good part of it reaches the cloud and the surface: the cloud layer (810 m) heats 12.1 instead of
  10.3 K/day (+17%), the clear air below it +0.2 to +0.3 K/day, the free troposphere +0.1 to +0.6 K/day (more with height).
- The cloud thins: LWP is 21% lower on average, and 20 to 30% lower in hours 1, 2 and 5. Cover falls most when the deck breaks
  up (0.64 against 0.54 in hour 6). The inversion stays 18 m lower. The surface fluxes barely move: the sea temperature is
  prescribed, and the extra sunlight goes into the atmosphere.
- Caveats: a coarse grid for stratocumulus (Maria's case runs at 35 m x 5 m), a thin cloud (20 g/m2), 6 h, and members
  from shifted starts. The direction and size are clear (all differences above are more than 10 standard errors, the
  surface fluxes apart), the exact numbers would change on the production grid.
- Scripts: `W/issues/sun/fss.sh` (one run), `ana/ss11.py` (the table), `ana/plot_ss11.py` (the figure).

![SS11 by day with rad_full_sun 0 and 1](img/07_ss11_full_sun.png)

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

- The background from `input_sounding` works in the time step since 22 Dec ([report 14](14_ss11.md)).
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
