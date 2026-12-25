# Surface layer and sub-grid turbulence against the Fortran (19 Dec 2026)

## What was tested

The C++ port of what `sfc_and_turb` (turb.F) does in an LES over water, and of
its terms in `solve1` (turbtend.F), against cm1-ucla `78c10fc` built with GNU
14.3, `-ffp-contract=off`:

- **Sub-grid scheme** (`Sgs`): `sgsmodel = 1`, 1.5-order TKE, `tconfig` 1 and 2,
  implicit vertical diffusion, with the UCLA change A1 (TKE diffuses vertically
  with 2 `kmv`; no TKE flux through the surface).
- **Surface layer** (`Surface`): `sfcmodel = 1` (BOMEX, RICO) with all its drag,
  roughness and flux options, and `sfcmodel = 3` (revised MM5, SFCLAYREV), with
  interactive or prescribed roughness length.

Three kinds of test, all with `cm1k_validate` and all physics of the case on
(Morrison included):

- **One call** from the Fortran's own input: `.s3` to `.sgs` (surface fields, K,
  stresses, TKE source terms), and the tendencies of `solve1`.
- **Free run** from t = 0, or from a cloudy state, compared at later steps.
- **Cold cloudy column, one call:** the BOMEX and RICO input cooled by up to
  90 K with random ice added, run through the original Fortran routine
  (`replay_turb.exe`).

| Reference | Options | Steps compared |
|---|---|---|
| BOMEX | prescribed fluxes and `ust` | one call at 1201, 1210, 1300; free 0 to 100 and 1200 to 1300 |
| RICO | constant drag, its own flux formula | one call at 2881, 2890, 2980; free 0 to 100 and 2880 to 2980 |
| BOMEX, 8 new runs | `sfcmodel` 3; 3 with `set_znt`; `tconfig` 2; both; `cecd` 1, 2, 3 and `set_znt` with bulk fluxes | one call at 1, 100, 1201, 1300; free 0 to 1300 |
| BOMEX, 1 new run | free-slip ground (`bbc = 1`), no surface fluxes | one call at 1, 100, 400; free 0 to 400 |
| RICO with `sfcmodel = 3`, 3 runs | fixed roughness; Charnock; cold water (stable) | one call at 1, 100, 2881, 2890, 2980 (cold: 1, 100, 400); free 0 to 100 and 2880 to 2980 (cold: 0 to 400) |
| Supercell, 1 km grid | real ice, snow and graupel; no surface layer | one call at 225, 300, 600, 900; free 0 to 900 (CPU also 299 to 900) |
| Ice columns from BOMEX and RICO | all phase branches of the stability function | one call |

## Results (measured)

| Test | CPU single | CPU double | A100 single | A100 double |
|---|---|---|---|---|
| One call, all references | identical | identical; 3 of 436 fields of the `cecd = 3` case need the exact dry-mass sum in the Fortran ([report 12](12_audit.md)) | identical | round-off; identical since report 12 |
| Free runs | identical | round-off; cold-water RICO and supercell drift, see below | identical | same as CPU |

- "Identical" means the same bits in every field at every owned point, up to
  1300 steps from the start. CPU: 1 to 16 ranks; A100: 1 and 4 GPUs.
- BOMEX and RICO were also run from cm1k's own initial state (PR 6): same result.
- A run split by cm1k's own restart dump continues with the same bits
  (`sgs_tests`).
- Double-precision free runs differ from the Fortran. The dry-mass correction
  adds a sum over the domain to the pressure in every step; the Fortran's sum
  depends on the rank count, cm1k's does not (report 01). Largest difference
  relative to a field's maximum:

| Case | cm1k against Fortran | Fortran against Fortran, other rank counts |
|---|---|---|
| BOMEX, 8 option runs, 1300 steps | 6e-10 (Exner perturbation) | not run |
| RICO from t = 0, 100 steps | 1.4e-8 (Exner perturbation; 7e-15 absolute), 2e-10 in the others | not run |
| Supercell, 600 steps | 2e-11 | 3e-11 |
| Supercell, 900 steps | 1.4e-6 (snow) | 1.2e-6 (snow) |
| RICO over cold water, 100 steps | 1e-11 | 1e-11 to 3e-10 |
| RICO over cold water, 400 steps | 4e-3 (Exner perturbation) | 2e-4 to 9e-4 (vapour) |

### Why double precision drifts

The order of the dry-mass sum explains all of it. With the same exact sum in the
Fortran (`oracle/exact_mass.patch`), cm1k is **bit-identical in double** on CPU:

| Case | Fortran ranks | Compared |
|---|---|---|
| RICO over cold water, steps 1, 2, 10, 100, 200, 300, 400 | 16 and 64 | 126 of 126 fields identical on each |
| Supercell, steps 225, 300, 600, 900 | 16 | 72 of 72 fields identical |

The flow then amplifies the last-bit difference, more than a million times from
step 100 to 400 over cold water, in the Fortran too. An earlier test, which gave
cm1k the Fortran's order of summation, did not reach identical bits because it did
not reproduce that order exactly.

## Moving grid (`imove = 1`)

With `sfcmodel = 3` the surface fields that the scheme carries over (`znt`, `ust`,
`tsk`) now move with the grid, as in `movesfc`: upwind WENO5, three Runge-Kutta
stages, sub-steps with a Courant number of at most 1.

References: RICO with Charnock roughness, moving at (-9.9, -3.2) m/s, dx = 100 m
(one sub-step) and 50 m (two).

| Test | CPU single | CPU double | A100 single | A100 double |
|---|---|---|---|---|
| One call, steps 1, 100, 2881, 2890, 2980, with `movesfc` by itself | identical | identical | identical | round-off |
| Free runs, 0 to 100 and 2880 to 2980 | identical | round-off | identical | round-off |

- A100 free runs from t = 0 were made at 50 m only.
- Not moved, as in the Fortran: `mol`. Not moved, unlike the Fortran: `hfx`, `qfx`
  and `qsfc`, which the scheme overwrites before it reads them, and the soil fields.
- The second rain total, which stays with the ground, was ported later ([report 12](12_audit.md)). A grid that follows
  a vortex (`do_adapt_move`) stops with an error.

**Verdict: pass.** cm1k now integrates the full BOMEX and RICO physics, and a storm
with ice, and reproduces the Fortran bit for bit in single precision, on CPU and
GPU.

There is no figure: the single-precision differences are zero everywhere.

Speed of the **whole model** at the time (faster now, [report 11](11_a100_speed.md)) on one A100 (40 GB, pool node, 384 x 384 x 75 points in single and
256 x 256 x 75 in double, mean over 50 steps):

| Set-up | Precision | Million point-steps/s |
|---|---|---|
| dynamics only, 1 water species | single | 115 |
| cloudy BOMEX, all physics except radiation, 10 species | single | 60 |
| dynamics only, 1 water species | double | 64 |
| cloudy BOMEX, all physics except radiation, 10 species | double | 33 |

The cost of the surface layer and turbulence alone was not measured.

## Differences from the Fortran's structure

- With `tconfig = 1` the horizontal and vertical K are the same numbers, so one
  array serves both.
- The vertical solvers drop the explicit part (`vialpha = 1` in constants.F, so
  its weight is zero). Elimination coefficients are shared by all scalars.
- Deformation and stresses are computed in one pass, and the shear production
  reuses the velocity gradients.

## Kept from the Fortran on purpose

- With `tconfig = 2`, vertical diffusion of w and `t33` use the **horizontal** K.
- At a free-slip boundary the stress is copied from the next level, not zero.
- With `set_ust = 1`, `exp(x) - 1` is zero in single precision if the wind is
  nearly calm, and the roughness length becomes infinite. BOMEX never gets there.

Each has an option in cm1k that corrects it: `fix_wdiff = 1`, `fix_free_slip = 1` and `fix_calm_znt = 1`
([STATE.md](../STATE.md), "Settings that CM1 does not have"). Unit tests check that each does what it says.

**The last two are now the default (22 Dec).** Maria fixed both in cm1-ucla `1915afa`
([cm1-ucla 6](https://github.com/mchinita/cm1-ucla/issues/6)), with no switch: zero stress at a free-slip boundary
(`tbc = 1` and `bbc = 1`; also the NBA models, which cm1k does not have) and `znt = za/max(1, exp(...) - 1)`.
cm1k follows: `fix_free_slip` and `fix_calm_znt` are on unless set to 0, the stress is set to an exact 0 as in the Fortran,
and the roughness is computed with her expression. `cm1k_validate` reads the code version in a reference's `cm1.log`
and turns both off for a reference built before `1915afa`, so that the older references still match.

**`fix_wdiff` in BOMEX (22 Dec).** Maria judges the horizontal K a choice of closure rather than a defect and keeps it
([cm1-ucla 7](https://github.com/mchinita/cm1-ucla/issues/7)); she asked whether clouds change. BOMEX with `tconfig = 2`, 6 h, means over hours 3 to 6,
single precision, members with other random perturbations, standard error of the difference:

| Grid | Members | Cover | LWP (g/m2) | Cloud top (m) | Largest w variance (m2/s2) | Boundary layer (m) |
|---|---|---|---|---|---|---|
| 100 m x 40 m | 16 + 16 | 0.0955 / 0.0961 (0.002) | 7.06 / 7.00 (0.18) | 1863 / 1843 (12) | 0.150 / 0.152 (0.002) | 1783 / 1782 (4) |
| 100 m x 20 m | 8 + 8 | 0.110 / 0.111 (0.002) | 7.12 / 7.55 (0.23) | 1860 / 1865 (16) | 0.167 / 0.169 (0.004) | 1773 / 1770 (6) |

(stock / `fix_wdiff = 1`.) No difference reaches 2 standard errors. Rain, cloud base and the cloud fraction profile do not change either.
The effect may be larger where dx/dz is larger, as on Maria's 35 m x 5 m SS11 grid. Runs and scripts: `/pscratch/sd/m/mahf708/cm1port/issues/w41`.

**`tke_shear`: the shear production of CM1 r21.1 (22 Dec).** CM1 r21.1 and r22.0 went back to r19's shear term in the sub-grid TKE equation:
viscosity at the w level times the averaged squared strain. r21.0, cm1-ucla and cm1k multiply stress by strain rate where each stress is and then average.
`tke_shear = 1` selects the newer form (with `fix_wdiff = 1` and `tconfig = 2`, S33 goes with the vertical viscosity, which upstream does not have). It is off by default.

*Checks (Frontier, single precision, `c904b2d`).* The default gives the checksums of `34ed59e` (BOMEX 2000 steps, RICO 3500). With the option, cm1k has the bits of cm1-ucla `1915afa`
with `oracle/tke_shear.patch`: stages 479/479 and free runs 57/57 at steps 1 to 100 for BOMEX (`tconfig` 1 and 2) and RICO, and 354/354 and 57/57 for cloudy BOMEX.
Without the option `tketen` differs, so the test is sensitive.

*Effect.* Old form / new form (t of the difference); BOMEX 32 + 32 members, hours 3 to 6; RICO 16 + 16, hours 20 to 24:

| Quantity | BOMEX, `tconfig = 1` | BOMEX, `tconfig = 2` | RICO |
|---|---|---|---|
| Cloud cover (%) | 9.65 / 9.53 (-1.2) | 9.54 / 9.55 (+0.1) | 15.41 / 15.67 (+1.9) |
| LWP (g/m2) | 6.53 / 6.49 (-0.4) | 6.89 / 6.96 (+0.6) | 20.1 / 20.5 (+1.0) |
| Surface rain (mm/day) | about 1e-5 (-1.6) | about 1e-5 (+0.5) | 0.069 / 0.078 (+0.8) |
| Largest w variance (m2/s2) | 0.150 / 0.149 (-1.3) | 0.149 / 0.150 (+0.4) | 0.168 / 0.167 (-0.2) |
| Boundary layer height (m) | 1777 / 1777 (-0.2) | 1780 / 1784 (+1.3) | 2480 / 2476 (-1.8) |
| Sub-grid TKE at 40 m (m2/s2) | 0.149 / 0.152 (+7.5) | 0.104 / 0.108 (+7.6) | 0.181 / 0.183 (+5.1) |
| Sub-grid TKE, mean over height | +1.0% (+2.9) | +1.7% (+3.6) | +1.0% (+2.5) |

Of 49 scalars, the 9 of sub-grid TKE have t above 2 and none of the other 40 does. In the same state the new shear term is 3 to 7% larger at 40 m, the first w level above
the ground, and within 3% above. The ensembles would miss changes below about 2 to 3% in cover, 3 to 4% in LWP and 30% in RICO's surface rain.
Not run: double precision, finer or flatter grids, SS11 and MAGPIE, `tke_shear = 1` with `fix_wdiff = 1`. Jobs 6217861, 6217980 to 6217983 and 6218046, 3.4 node-hours; files in `F/tkeshear`.

## Smagorinsky (`sgsmodel = 2`, 25 Dec)

CM1's `turbsmag`: K_m = (Cs Δ)² sqrt(S² - N²/Pr) with Cs = 0.178 and Pr = 1/3, at the w levels; the squared strain is taken where each
component lives and then averaged. There is no sub-grid TKE. Off by default. `tke_shear = 1` stops with an error.

*Checks on CPU* (gfortran in a cloud container, cm1-ucla `f18f4d5`, one rank, 32 x 32 columns, constant time step, tolerance 0). Single precision:

| Case | Every stage, steps 1, 2, 10, 100 | Stages, steps 1201 and 1300 (cloudy) | Free run from 0: steps 1, 2, 10, 100 | Free run from 0: steps 1201, 1300 |
|---|---|---|---|---|
| BOMEX, `tconfig = 1` | 443 of 443 | 210 of 210 | 72 of 72 | 36 of 36 |
| BOMEX, `tconfig = 2`, `idiss = 1` | 443 of 443 | 210 of 210 | 72 of 72 | 36 of 36 |
| RICO, `tconfig = 1` | 443 of 443 | 210 of 210 | 72 of 72 | 36 of 36 |
| BOMEX, free slip (`bbc = 1`), `tconfig = 2`, `ramp_sgs = 1` | 323 of 323 | not run | 72 of 72 | 18 of 18 (step 400) |

The numbers are fields with identical bits; free runs from step 1200 match too. Double precision (BOMEX, `tconfig = 1`): the sub-grid stages are identical; `pp3d`, `rho` and `prs` after the
dry-mass correction are not, and a free run from step 1200 to 1300 drifts by about 1e-12. This Fortran has the stock, order-dependent mass sum
(see "Why double precision drifts").

*Checks on Frontier* (`f246ef9`, job 6231249; tolerance 0; the double-precision Fortran has the exact mass sum):

| Case | Stages | Free run from 0 | Free run from a later step |
|---|---|---|---|
| BOMEX, `tconfig = 2`, `idiss = 1`, single, 1 GPU | 436 of 436 | 72 of 72 | 36 of 36 (1200) |
| Supercell with ice, single, 1 GPU | 332 of 332 | 72 of 72 | not run |
| RICO, single, 1 and 4 GPUs | 533 of 533 | 90 of 90 | 54 of 54 (2880) |
| RICO, double, 1 and 4 GPUs (stages: job 6231503) | 533 of 533 | 90 of 90 | 54 of 54 (2880) |

- The default gives the checksums and output files of main (`64b223f`) in single precision: BOMEX and RICO for 1500 steps, BOMEX with `tke_shear = 1` for 500. Only the headers of the restart files differ.
- Unit tests: 59 of 59 in both precisions on the GPU.
- RICO for 1 h with a restart halfway ends with the checksum of the unbroken run, also between 1 and 4 GPUs, and with `smag_cs = 0.23`, `smag_wall = 1`.

*RICO, 20 km, 40 m, 6 h, means over hours 3 to 6* (job 6231380, one run each, 6 km top with an extended sounding that is not in the repository):

| Quantity | TKE | TKE, second seed | `sgsmodel = 2` | with 0.23 and `smag_wall` |
|---|---|---|---|---|
| Cloud cover (%) | 15.0 | 14.9 | 15.3 | 14.8 |
| LWP with rain (g/m2) | 11.2 | 11.0 | 11.1 | 11.1 |
| Surface rain (mm/day) | 0.019 | 0.013 | 0.014 | 0.025 |
| Largest w variance (m2/s2) | 0.180 | 0.178 | 0.180 | 0.176 |
| K at 200, 600, 1500 m (m2/s) | 0.50, 0.15, 0.082 | 0.50, 0.15, 0.081 | 0.45, 0.15, 0.080 | 0.70, 0.24, 0.125 |
| Steps in 6 h (`adapt_dt = 1`) | 5402 | 5402 | 5411 | 5928 |

The two seeds differ by about 40% in rain, so these runs show no effect on rain. The larger K of the last column reaches the diffusion limit of the time step. Waves shorter than 3 dx hold
0.2 to 1.1% of the w variance in all runs: no grid noise with the WENO advection. Not run: centred advection with this scheme, finer grids, longer than 6 h. Files in `F/smag`.

**Against the published RICO runs.** Matheou et al. (2011) use Cs = 0.23, so their viscosity is 1.66 times CM1's at the same strain; they shorten
the length near the ground and use the strain without its trace. Their "SMV" has CM1's layout; their "SMC" has everything at the cell centres, which cm1k does not have.
Two options, both off by default and only with `sgsmodel = 2`, close most of the gap: `smag_cs = 0.23` sets the coefficient, `smag_wall = 1` the
length, 1/(Cs l)² = 1/(Cs Δ)² + 1/(κz)². The Fortran has neither, so unit tests check them against the formula for uniform gradients of all three velocities and of temperature.
What still differs from the public UCLA-LES source (`sgsm.f90`; it may not be the version of 2011), from reading it, with no run compared:

- Strain without trace and without density weight.
- K = l² S sqrt(max(0, 1 - Ri/Pr)) with Ri at least -1. In unstable air K is at most 2 l² S; cm1k has no such limit. In very stable air K is zero; cm1k keeps 1e-5 l².
- K at the surface and the top is that of the next level. cm1k has κ z0 u* at the surface and zero at the top.
- N² is computed in another way.

Lamaakel and Matheou (2022) use a stretched-vortex model, which cm1k does not have.

## Not ported, and not tested

- Stop the run with an error: land, slab and ocean mixed layer, `sfcmodel` 2, 4
  to 7, `isftcflx > 0`, domain-mean surface winds (`testcase` 1, 2, 9, 11, 14),
  `testcase` 13, explicit vertical diffusion, sub-grid models other than 1 and 2, and
  `bbc = 3` without the sub-grid scheme.
- Ported but not tested: the extra gustiness for grid spacings above 5 km, and
  `testcase = 6`.

## Reproduce

```bash
W=/pscratch/sd/m/mahf708/cm1port
cm1k_validate $W/runs/cloudy_ref/rico_sp stages 2881 2890 2980 --tol 0
cm1k_validate $W/runs/cloudy_ref/rico_sp run 2881 2890 2980 --from 2880 --tol 0
cm1k_validate $W/sgs/ref1/sfc3_sp run 1 100 1200 1201 1300 --tol 0
cm1k_validate $W/sgs/ref1/ice_rico_sp turb 2980 --tol 0
cm1k_validate $W/runs/cloudy_ref/supercell_sp run 300 600 900 --tol 0
```

New references: `W/sgs/60-sgs-ref.sh`, `61-sgs-var.sh`, `66-sgs-slip.sh` (made
with `oracle/run/rrun.sh` and `oracle/cold_case.py`). Logs in `W/sgs`: CPU
`logs/cpu4`, `logs/cpu5`, `logs/super`; A100 `gpu4`, `gpu5`; drift
`logs/growth`, `logs/mo2`, `logs/exact` (Fortran with the exact sum: `oracle_exact`),
Fortran controls `cold`; moving grid `logs/move`, `logs/move2`, `gpu6`, `gpu7`;
reviews `review`.
