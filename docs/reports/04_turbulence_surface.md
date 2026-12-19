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
  (`replay_turb.exe`), because no reference run has ice.

| Reference | Options | Steps compared |
|---|---|---|
| BOMEX | prescribed fluxes and `ust` | one call at 1201, 1210, 1300; free 0 to 100 and 1200 to 1300 |
| RICO | constant drag, its own flux formula | one call at 2881, 2890, 2980; free 0 to 100 and 2880 to 2980 |
| BOMEX, 8 new runs | `sfcmodel` 3; 3 with `set_znt`; `tconfig` 2; both; `cecd` 1, 2, 3 and `set_znt` with bulk fluxes | one call at 1, 100, 1201, 1300; free 0 to 1300 |
| BOMEX, 1 new run | free-slip ground (`bbc = 1`), no surface fluxes | one call at 1, 100, 400; free 0 to 400 |
| Ice columns from BOMEX and RICO | all phase branches of the stability function | one call |

## Results (measured)

| Test | CPU single | CPU double | A100 single | A100 double |
|---|---|---|---|---|
| One call, all references | identical | identical, except 3 of 436 fields in the `cecd = 3` case | identical | round-off |
| Free runs | identical | round-off | identical | round-off |

- "Identical" means the same bits in every field at every owned point, up to
  1300 steps from the start. CPU: 1 to 6 ranks; A100: 1 and 4 GPUs. The `bbc = 1`
  case was run on the CPU only.
- Double precision free runs differ from the Fortran because its dry-mass
  correction depends on the rank count (see report 01). The largest difference
  relative to a field's maximum is 6e-10 over 1300 steps of the new BOMEX runs,
  in the Exner perturbation, which is a small difference of numbers near 1. In the cold RICO run it is 1.4e-8
  in that field (7e-15 in absolute terms) and 2e-10 in the others.

**Verdict: pass.** cm1k now integrates the full BOMEX and RICO physics and
reproduces the Fortran bit for bit in single precision, on CPU and GPU.

There is no figure: the single-precision differences are zero everywhere.

Speed of the **whole model** on one A100 (40 GB, pool node, 384 x 384 x 75 points in single and
256 x 256 x 75 in double, mean over 50 steps):

| Set-up | Precision | Million point-steps/s |
|---|---|---|
| dynamics only, 1 water species | single | 115 |
| cloudy BOMEX, all physics except radiation, 10 species | single | 57 |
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

## Not ported, and not tested

- Stop the run with an error: land, slab and ocean mixed layer, `sfcmodel` 2, 4
  to 7, `isftcflx > 0`, domain-mean surface winds (`testcase` 1, 2, 9, 11, 14),
  `testcase` 13, explicit vertical diffusion, sub-grid models other than 1, and
  `bbc = 3` without the sub-grid scheme.
- Ported but not tested: the extra gustiness for grid spacings above 5 km, and
  `testcase = 6`.
- Ice has been tested on artificial columns only.

## Reproduce

```bash
W=/pscratch/sd/m/mahf708/cm1port
cm1k_validate $W/runs/cloudy_ref/rico_sp stages 2881 2890 2980 --tol 0
cm1k_validate $W/runs/cloudy_ref/rico_sp run 2881 2890 2980 --from 2880 --tol 0
cm1k_validate $W/sgs/ref1/sfc3_sp run 1 100 1200 1201 1300 --tol 0
cm1k_validate $W/sgs/ref1/ice_rico_sp turb 2980 --tol 0
```

New references: `W/sgs/60-sgs-ref.sh`, `61-sgs-var.sh`, `66-sgs-slip.sh` (made
with `oracle/run/rrun.sh` and `oracle/cold_case.py`). Logs: `W/sgs/logs/cpu2` (CPU), `W/sgs/gpu3`
(A100), `W/sgs/review` (codex, agy).
