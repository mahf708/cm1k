# Fortran oracle

The Fortran CM1 (cm1-ucla, r21.0, commit `88627d6`) is the reference that cm1k is checked against, bit for bit.
Older references still match:
- Before 21 December 2026 they are from `78c10fc`, which is `e640474` with `rad_full_sun = 0` and the start minute
  ignored; `cm1k_validate` sets `rad_full_sun = 0` for a reference whose namelist does not name it, unless its `cm1.log`
  names `e640474` or a later pin, where 1 is the default.
- Before 22 December 2026 they are from `78c10fc` or `e640474`, which copy the stress of the next level to a
  free-slip boundary and do not limit the roughness length in calm air. `cm1k_validate` reads the code version in
  the reference's `cm1.log` and sets `fix_free_slip = 0` and `fix_calm_znt = 0` unless it is `1915afa` (or a later
  pin listed in `has_1915afa`).
- SS11 references from before `f18f4d5` (22 December 2026) start without the cloud of the sounding; `cm1k_validate` sets
  `fix_cloud_start = 0` for them (`has_f18f4d5`). The other cases have the same bits in `1915afa` and `f18f4d5`.
- References from before `c07c3ce` (22 December 2026) do not fill negative condensate from the vapour; `cm1k_validate` sets `fix_clip_water = 0`
  for them, `f18f4d5` included.
- References from before `b72a59e` (25 December 2026) with `adapt_dt = 1` do not limit the sum of the Courant numbers; `cm1k_validate` sets
  `cfl_sum = 0` for them unless their namelist names it. References with a fixed step, most of those listed here, do not depend on it.
- References from before `88627d6` (29 December 2026) have the radiative heating and the cloud paths of RRTMG with the mass of the moist air, and with `adapt_dt = 1` a first step that
  sees `viscosity`; `cm1k_validate` sets `fix_rad_heating`, `fix_rad_clouds` and `fix_first_dt` to 0 for them.
This directory holds what is needed to rebuild the instrumented Fortran and every reference data set.
Where the data sets are: [docs/LOCATIONS.md](../docs/LOCATIONS.md).

| File | Purpose |
|---|---|
| `cm1dump.patch` | All source changes against cm1-ucla `88627d6`: the dump code and its hooks. No change to the model's arithmetic. `cm1dump_78c10fc.patch`, `cm1dump_e640474.patch`, `cm1dump_1915afa.patch`, `cm1dump_f18f4d5.patch`, `cm1dump_b72a59e.patch`: the same against older pins (`build.sh` takes `cm1dump_<pin>.patch` when it exists) |
| `tke_shear.patch` | Optional: shear production of sub-grid TKE as in CM1 r21.1 and r22.0 (`solve1.F`), the reference for `tke_shear = 1` |
| `exact_mass.patch` | Optional: an exact dry-mass sum, so that DP results do not depend on the rank count and match cm1k bit for bit |
| `shells_test.patch` | Optional: the two source edits behind the references for nudging and parcels (vapour nudging from level 40 as Mulhern et al. (2026) have it, and 12 x 12 x 12 first parcel positions 1 km apart); cm1k has them as `lsnudge_zmin` and `prcl_*` |
| `split_order.patch` | Optional, test only: the environment variables `CM1_HORDER` and `CM1_VORDER` set the order of the horizontal and of the vertical advection apart (`adv.F`, `param.F`); stock CM1 forces both to `weno_order` when WENO is on. With neither set the model is unchanged. Applies to `f18f4d5`, `c07c3ce` and `b72a59e`. [Report 16](../docs/reports/16_moving_grid.md) |
| `set_makefile.py`, `env_cpu.sh`, `build.sh` | Perlmutter GNU flags for single (SP) and double (DP) precision, modules, full build |
| `build_asr.sh`, `asr_hooks.py`, `run/magpie_ref.sh` | The Fortran with `testcase = 17` from a clone of the private cm1-ucla (`88627d6`), with the dump hooks (dp: exact means too), and one small MAGPIE run ([MAGPIE.md](../docs/MAGPIE.md)) |
| `run/rrun.sh` | One run: namelist edits (more with `EXTRA="sfcmodel=3 set_flx=0"`), dump settings, launch |
| `run/replay_all.sh`, `replay/` | Call one Fortran routine again from its dumped inputs and compare with its dumped outputs |
| `cmpdump.py` | Compare two state or stage dumps on the global grid (any rank counts) |
| `cmproutine.py` | Compare two per-routine directories |
| `globaldump.py` | Assemble the state and stage dumps of a multi-rank run into the layout of a one-rank run |
| `cold_case.py` | Cools a `.s3` stage and adds ice, to test the ice branches of the stability function with `replay_turb.exe` |
| `run/replay_movesfc.sh`, `run/replay_rrtmg.sh` | The same check for the moving surface fields and for RRTMG |
| `rrtmg_tables_dp.py` | 8-byte copies of the RRTMG tables, which a DP build needs |
| `run/replay_turb.sh`, `replay/gen_turb.py` | The same check for the surface layer and subgrid turbulence |
| `mergedump.py` | Merge the per-rank dumps of `morrison`, `rrtmg` or `movesfc` into one global directory without halos |
| `maxima.py` | Domain maxima of chosen fields |
| `cmpcm1nc.py` | Compare netCDF output of CM1 and cm1k: snapshots, statistics, profiles |
| `cmpnc.py` | Compare netCDF files of two cm1k runs bit for bit |
| `compare_runs.py` | Largest differences between a cm1k and a Fortran run with the same random numbers |
| `plot_cases.py` | Figure of report 08 |
| `ensemble_stats.py`, `plot_ensemble.py` | Mean and spread of a seed ensemble, and its figure |
| `three_sigma.py` | The acceptance test of `docs/PLAN.md`: 3 sigma check and Fisher's exact test |
| `cm1seed.patch`, `build_seed.sh`, `run/ens_run.sh` | Seed hook for the ensembles, its build, one member |
| `env_frontier.sh` | Modules for building the Fortran on Frontier |

## Build

```bash
export CM1PORT=/path/to/work        # builds go to $CM1PORT/build, runs to $CM1PORT/runs/routine
export CM1_SRC=/path/to/cm1-ucla    # default: externals/cm1-ucla (private submodule); never modified
oracle/build.sh sp oracle_sp        # about 5 min; also builds replay/replay_*.exe
oracle/build.sh dp oracle_dp
```

- Run from a compute node or with `nice` on a login node (`NPROC` sets the number of jobs).
- gfortran 14.3 (PrgEnv-gnu 8.7.0), cray-mpich 9.1.0, parallel netCDF 4.9.2.3. `-O2 -march=native -ffp-contract=off`.
- DP adds `-fdefault-real-8 -fdefault-double-8`, maps the MPI real types to 8 bytes, and maps the 4-byte kind that RRTMG
  longwave hard-codes to the default real.
- `CM1_PIN` picks another commit of `$CM1_SRC` (default `88627d6`).
- `rrun.sh` reads namelists from `$CM1PORT/cm1-ucla`, or from `CM1_UCLA`. `ADD11="name=value ..."` adds
  entries to `&param11` that the case namelists do not have, such as `rad_full_sun=1`.

## Run

`rrun.sh <case dir> <bomex|rico|dyn|dynz|supercell|ss11> <build> <ranks> <steps> <routines|-> <routine steps|-> [state steps|-] [stage steps]`,
inside an allocation (it calls `srun`; in the CPU pool it uses `$POOL_NODES`). It starts from the cm1-ucla `les_ShallowCu` (BOMEX,
64×64×75) or `les_ShallowCuPrecip` (RICO, 128×128×100) namelist and changes only `adapt_dt=0` (fixed dt: 3 s, 5 s), `timax`,
`tapfrq`, `rstfrq` and `ppnode`; the difference is kept in `namelist.diff`.

| Reference | Command after `rrun.sh` |
|---|---|
| BOMEX dry | `ref_sp_n16 bomex oracle_sp 16 100 - - 0,1,10,100` |
| RICO dry | `ref_sp_n16 rico oracle_sp 16 100 - - 0,1,10,100` |
| BOMEX cloudy, all stages | `o_bomex_sp_n16 bomex oracle_sp 16 1300 morrison 1201,1210,1300 1200,1201,1210,1300 1201,1210,1300` |
| RICO cloudy, with rain | `o_rico_sp_n64 rico oracle_sp 64 2980 morrison 2881,2890,2930,2980 2880,2881,2890,2980 2881,2890,2980` |
| Supercell, with ice | `ice_sp_n64 supercell oracle_sp 64 900 morrison 225,300,600,900 0,224,225,299,300,599,600,899,900 225,300,600,900` |
| RICO with `sfcmodel=3`, fixed roughness | `sfc3z_sp_n64 rico oracle_sp 64 2980 - - 0,1,99,100,2880,2881,2890,2980 1,100,2881,2890,2980`, after `EXTRA="sfcmodel=3 oceanmodel=1 cecd=3 xland0=2.0 set_znt=1 cnst_znt=0.0002"` |
| RICO, moving domain | `mv50_sp_n64 rico oracle_sp 64 2980 movesfc 1,100,2881,2890,2980 0,1,99,100,2880,2881,2890,2980 1,100,2881,2890,2980`, after `EXTRA="sfcmodel=3 oceanmodel=1 cecd=3 xland0=2.0 set_znt=0 imove=1 umove=-9.9 vmove=-3.2 dx=50.0 dy=50.0"` (`mv100`: without dx, dy) |
| RICO with RRTMG | `radday_sp_n64 rico oracle_sp 64 2980 rrtmg 12,2880,2976 0,1,2,12,13,2880,2881,2890,2976,2977,2980 2,13,2881,2890,2977`, after `EXTRA="radopt=2 dtrad=60.0 ctrlat=18.0 ctrlon=-61.5 year=2004 month=12 day=20 hour=13 minute=0 second=0"` (dusk: hour 19; sunset: hour 21, 390 steps, rrtmg at 0,360,372,384) |
| SS11 on a small grid | `ss11_sp_n64 ss11 oracle_sp 64 4800 morrison,rrtmg,movesfc 1200,4800 0,1,1200,1201,4800 1,1201,4800` |
| Supercell with hail; RICO with Seifert-Beheng rain | as above, after `EXTRA="ihail=1"`; `EXTRA="irain=1"` |
| Dynamics only | `dyn_sp_n1 dyn oracle_sp 1 100 - - 0,1,2,10,100 1,2,10,100` (`dynz`: stretched z) |

`EXTRA="name=value ..."` in the environment changes further namelist entries. The supercell needs `output_format=2` and `restart_format=2`
(set by the script): CM1's GrADS output stops a DP run.

DP: the same with `oracle_dp`; with `radopt=2` also set `RRTMG_DATA` to the directory with the 8-byte tables. "Dry" means before any cloud forms; moisture is on.

**What to expect.** SP results do not depend on the rank count. DP results do, at rounding level, because the dry-mass correction
(`apmasscon=1`) uses a global sum: compare DP runs with the same number of ranks, check a tolerance,
or build with `exact_mass.patch`.

## Dump settings (environment variables)

| Variable | Effect |
|---|---|
| `CM1_DUMP_DIR` | Output directory. Nothing is dumped unless it is set |
| `CM1_DUMP_STEPS` | Steps for the full state, e.g. `0,1,10` (at most 100); or `CM1_DUMP_EVERY=n` (default: every step) |
| `CM1_DUMP_STAGES` | Steps for the stage dumps |
| `CM1_DUMP_ROUTINES`, `CM1_DUMP_ROUTINE_STEPS` | Routines (`morrison`, `movesfc`, `rrtmg`) and steps for the argument dumps |

## Format

```
<CM1_DUMP_DIR>/[rank_RRRR/]step_NNNNNN/                           state at the end of step N (0: initial state)
                           step_NNNNNN.<stage>/                   at a point inside step N
                           routine/<name>/step_NNNNNN/{in,out}/   arguments of one call inside step N (rrtmg: in, lw, sw, out)
```

The `rank_RRRR` level exists only in runs with more than one rank. Step N is the value of `nstep` during the step, so the stage and
routine dumps of step N lie between state N-1 and state N.

- **`<name>.bin`**: raw array, no header, little-endian, 4-byte (SP) or 8-byte (DP) reals, Fortran order (i fastest), **halos included**.
- **`index.txt`**: one line per array, `name kind ndims lb1 ub1 [lb2 ub2 [lb3 ub3 ...]]`. `kind` is the size in bytes, `lb:ub` the local
  Fortran bounds. Owned cells are `1:ni, 1:nj, 1:nk`; 3 halo cells in x and y, 1 in z. u-type arrays have one more point in x, v-type in y,
  w-type in z (the level `nk+1` is the top face). 2-D fields have a third dimension `1:1`. Lines starting with `#`:
  - `#step_time N t`: step and model time (s). `t` is the end of step N in the state dump and in `s3`, `sgs`; the start of it in `s1`, `s2`, `mp`.
  - `#decomp nodex nodey myi myj myi1 myi2 myj1 myj2`: ranks in x and y, this rank's position, its global cell range.
  - `#mass m1 m2`: total dry mass at t=0 and before the last correction. `#routine name in|out N`.
- **`scalars.txt`** (stages and routines): `name type value hex`, type `r4`, `r8`, `i4` or `l`. Use `hex`, the exact bits.
- **`in/constants.txt`** (Morrison): same format; the constants the module derived at initialisation. For checking a port, not inputs.

```python
import numpy as np
def read(d, name):
    t = next(l.split() for l in open(f"{d}/index.txt") if l.split()[0] == name); b = list(map(int, t[3:]))
    a = np.fromfile(f"{d}/{name}.bin", f"<f{t[1]}").reshape([b[i+1]-b[i]+1 for i in range(0, len(b), 2)], order="F")
    return a, b[0::2]      # a[i-lb1, j-lb2, k-lb3] is Fortran name(i,j,k)
```

## Stages

| Stage | Point in `cm1.F` | Use it for |
|---|---|---|
| `s1` | after `solve1` | start of the RK loop |
| `s2` | after `solve2` | end of the dynamics; before the microphysics |
| `mp` | after the microphysics | whole microphysics step, with `s2` |
| `s3` | before `sfc_and_turb` | input of the surface layer and subgrid turbulence |
| `sgs` | after `sfc_and_turb` | their output, same fields as `s3` |

Grid and base-state arrays are in the state dumps and do not change during a run.
`sfc_and_turb` runs at the end of step N, after `solve3` and the state dump of step N; the dynamics of step N+1 use its output.

Ready-made one-rank cases with all stages, for BOMEX and RICO in SP and DP, are in `cloudy_ref` (see LOCATIONS.md): each has
`namelist.input` and `dump/` with step 0, the states and the stages, as `cm1k_validate <case> stages N...` expects. They were assembled from
16- or 64-rank runs by `globaldump.py`. `run/mkref.sh` does this and tests the result. Against a real 1-rank BOMEX run all 1421 arrays are identical on owned points. Halo cells that the model
never exchanges (corners) differ, as they would between any two decompositions.

## Surface layer and subgrid turbulence

This table is for `sfcmodel=1`; the next section has `sfcmodel=3`.

`sfc_and_turb` (turb.F) with `sfcmodel=1`, `sgsmodel=1`, `tconfig=1`. Input: `step_N.s3` plus the grid and base state in `step_N`.
Output: `step_N.sgs`, with the same fields, so an output that the call does not write holds its old value. Order of the calls:

| Part | Routine | Reads | Writes |
|---|---|---|---|
| start-up ramp (`ramp_sgs=1`, 222-246) | in `sfc_and_turb` | cm0, `rtime`/`ramp_time` | cme ce1 ce2 csm |
| surface wind, `psfc` | in `sfc_and_turb` | u3d v3d prs | u1 v1 s1 t1 psfc |
| boundary-layer height | in `sfc_and_turb` (573-600) | th3d q3d (water species) | hpbl |
| drag, roughness | `getcecd` (sfcphys.F) | s1 zh xland (znt) | cd ch cq znt ust u10 v10 s10 |
| heat and moisture flux | `sfcflux` | psfc tsk th3d q3d_qv s1 s10 ch cq mavail | thflux qvflux qsfc, qbudget_08 |
| 2-m values etc. | `sfcdiags` | the above, hpbl dsxy | wspd br hfx qfx th2 t2 q2 ... |
| halos of 2-D fields | | | ust u1 v1 s1 znt wspd, then zntmp = znt |
| stability | `calcnm` | th3d pp3d prs q3d | nm |
| deformation, strain | `calcdef` | u3d v3d w3d rho rf | defv defh t11..t33 (strain times density) |
| length scale, K | `tkekm` | tkea nm cme ce1 ce2 | lenscl dissten kmh kmv khh khv |
| surface values | `tkebc` | zntmp ust | tkea kmh kmv khh khv at k=1; then tke3d at k=1, nk+1 |
| stress | `gettau` | kmh kmv ust u1 v1 s1 | stau t11..t33 (stress) |
| diagnostic | `getepst` | stress, wind | epst |

- `tkea` is read at its new value: `solve3` has already advanced it. Its tendency terms are in `solve1`/`solve2` of the next step.
- The ramp runs on every call, but once `rtime` reaches `ramp_time` (1800 s in RICO) it no longer changes anything. The BOMEX and RICO windows
  are later than that, so only the `rico_sfc3*` cases (steps 1 and 100) test it.
- **Not used in the BOMEX and RICO windows:** `csm`, `cm0` (but see the ramp), `rth0s`, `pi0s`, `rznt`, `ustt ut vt st`, number concentrations, `rmh`, `thv0`, `rr`.
- **Compare owned points and the face halos, not the corners.** `khh` and `khv` corners are never exchanged: they keep their initial value, which
  `tkebc` then uses at k=1. Nothing reads them afterwards.
- BOMEX prescribes the fluxes and `ust` (`set_flx=1`, `set_ust=1`). RICO uses constant drag (`cecd=1`) and its own flux formula on `s1`
  (`testcase=7`, sfcphys.F). **Not tested by any case:** the bulk fluxes `ch*s10` and the wind-dependent drag (`cecd=2,3`) of `sfcmodel=1`, land points,
  `tconfig=2`, ice in `calcnm`, and the low-resolution term in `sfcdiags`.
- Constants (`karman`, `c_l`, `repsm1`, ...) come from `constants.F` and are not in the dump.

`replay/replay_turb.exe` repeats this sequence with the original routines, on the ranks of the dump. All arrays are bit-identical on every rank,
halos included: BOMEX SP and DP (48 comparisons each), RICO SP and DP (192 each).
Which arrays matter was tested by filling one input at a time with NaN (`REPLAY_POISON`); that is strong but not full proof, because a
comparison with NaN can hide a read. The one-rank cases give the same result except in corner halo cells and the last bits of `qbudget_08`.

### `sfcmodel=3`: revised WRF surface layer (SS11, MAGPIE)

With `sfcmodel=3`, `SFCLAYREV` (sfclayrev.F) and `SLAB` (slab.F) replace `getcecd`, `sfcflux` and `sfcdiags`; the rest of the table is
unchanged. `.s3` and `.sgs` then hold 28 more 2-D arrays: every argument of the two routines except the soil arrays, which only land uses.
RICO with other surface settings (one-rank cases in `cloudy_ref`, SP and DP):

| Case | Settings on top of `sfcmodel=3 oceanmodel=1 cecd=3 xland0=2` | Tests | Steps |
|---|---|---|---|
| `rico_sfc3z` | `set_znt=1 cnst_znt=0.0002`, as in `les_SCT_SS11` | fixed roughness | 1 100 2881 2890 2980 |
| `rico_sfc3c` | `set_znt=0` | Charnock roughness, which depends on the wind | 1 100 2881 2890 2980 |
| `rico_sfc3s` | `set_znt=0 tsk0=293 tmn0=293` | cold water: stable regime 1, moisture flux cut off at zero | 1 100 400 |

- **`cecd` has no effect with `sfcmodel=3`.** Only `getcecd` reads it, and that is not called. `isftcflx` (0 here) selects the drag and scalar
  roughness instead, and `set_znt` decides whether `znt` follows the wind. With `set_znt=1` and `cnst_znt=0`, as in RICO's namelist, `znt`
  would be 1e-12 m: set `cnst_znt`.
- RICO's own flux formula (`testcase=7`) is in `sfcflux`, so it is bypassed: the fluxes come from similarity theory.
- The scheme has memory. It reads the old `ust`, `ustm`, `znt`, `mol` and `qsfc`; `ust` and `ustm` are averaged with their old values; and `znt` is
  updated last, so `z0t`, `z0q` and the fluxes use the roughness of the previous step.
- `ustm` is declared `INTENT(OUT)` in `SFCLAYREV1D` but read there. gfortran gives the intended result; a port must treat it as in/out.
- Heights come from `dz*rmh`, density from `rf(:,:,1)`, and `thflux = hfx/(cpmm*rf)`. `ch` and `cq` are copies of `ck`, for output only.
- Over water `SLAB` only writes `capg`, `qsfc` and `chklowq`; `tsk` stays fixed. It is skipped when `update_sfc` is false.
- With `imove=1`, `solve3` (795-) also advects `znt ust hfx qfx qsfc tsk tmn` with `movesfc`, but not `ustm` and `mol`. See "Moving domain".
- **Not tested:** land, the neutral regime, `isftcflx=1,2`, the 2.85e-3 m limit on `znt`, RRTMG fluxes, `testcase=16,17`.

Replays are bit-identical on every rank, halos included: 320 comparisons each for `rico_sfc3z` and `rico_sfc3c` in SP and in DP, 48 each for
`rico_sfc3s`. In SP, 1 and 64 ranks agree bit for bit at step 100.

## Morrison microphysics

`s2` to `mp` covers the whole step in `mp_driver.F` (line numbers of the unpatched file):

1. `pdefqtest` (507-512) on qv, qc, qr, qi, qs, qg: sets small values to zero and rescales the column to keep its mass. Number
   concentrations are untouched. In the BOMEX window it changes qc in 65% of the cells and qr in 34%, by at most 1.3e-6 kg/kg.
2. T from theta and pi (102); `MP_GRAUPEL` (546), which includes sedimentation, saturation adjustment and surface rain.
3. Back to theta and pi' (605-615), only in cells where |dT| >= `tsmall` or |dqv| >= `qsmall`.

The routine dump isolates `MP_GRAUPEL` itself: `in/` holds every argument it reads, `out/` every one it writes. Port the routine against
`routine/morrison`, then the whole step against `s2` and `mp`. Names are those of the dummy arguments; note:

- `t3d` is temperature (K). `nni ns nr ng` are per kg. Ignore `nc`: in these cases
  the driver passes a work array, and the routine sets the droplet number itself (`ndcnst`·1e6/rho, line 1830).
- `rr` is **rho**, not 1/rho: the driver passes a copy of `rho`, filled only in owned cells.
- `rainnc` accumulates in cm; `prate` is in mm/s. `tcond tevac tevar train` are double-precision domain sums.
- `ddz` is dz·rmh, `pii` the Exner function, `w` is on faces.

The routine uses no horizontal neighbours, so each column stands alone. `mergedump.py <dump root> morrison <step> <out dir>` writes one
128×128 data set from all ranks, with no horizontal halos (k still runs 0:nk+1). A replay of it is bit-identical in every array; its
budget sums agree only to rounding, because the ranks' partial sums are added in another order.

`replay/replay_morrison.exe <step dir> <out dir>` sets the module constants, reads `in/`, calls the original `MP_GRAUPEL` and writes
its outputs in the same format; `run/replay_all.sh` does that for every rank and step and compares them with `out/`. A bit-identical replay
shows that `in/` is complete apart from constants set by `graupel_init`, which are in `constants.txt`. With `do_subcloud_homog` the routine's
budgets need an MPI sum, so that option can only be replayed from a 1-rank dump (it is off in BOMEX and RICO).
The BOMEX and RICO data are warm: no ice, snow or graupel is present. Use the supercell for the ice processes.

### Ice: the supercell

`supercell_{sp,dp}` is CM1's stock storm (120x120x40, dx = 1 km, dz = 500 m, dt = 6 s fixed) with Morrison. Changed from the stock namelist:
periodic sides, no domain motion, `advwenov=2`, `idiss=0`, and `ihail=0`, `iautoc=0` as in the LES cases. `ndcnst` stays 250 (RICO 70, BOMEX
100). It tests the physics, not a realistic LES. The surface layer is off and the bottom is free-slip, so `.s3` and `.sgs` have no surface data.

Largest values in the input of `MP_GRAUPEL`, SP (DP agrees to about 1%):

| Step | qc g/kg | qr g/kg | qi g/kg | qs g/kg | qg g/kg | w m/s | What is there |
|---|---|---|---|---|---|---|---|
| 225 | 5.43 | 5.29 | 0.00025 | 0.0026 | 0.12 | 18.5 | first ice, no melting yet |
| 300 | 3.21 | 7.51 | 0.79 | 1.84 | 8.39 | 29 | first melting graupel (200 cells), first ice below -40 C |
| 600 | 5.32 | 7.87 | 2.37 | 1.13 | 10.2 | 55 | mature updraft, anvil |
| 900 | 6.92 | 9.13 | 2.31 | 1.01 | 11.7 | 53 | about 78000 cells with graupel, 8600 of them above 0 C |

All 256 replays in SP and all 256 in DP are bit-identical. In SP, 1 and 64 ranks agree bit for bit in every state and stage dump.
**Not tested:** prognostic droplet number, and the droplet numbers of the LES cases together with ice.

### Other settings: hail, and Seifert-Beheng rain

| Case | Setting | What is there | Replays |
|---|---|---|---|
| `supercell_hail` | the supercell with `ihail=1`, its stock value | same steps as above; largest qg 13.7 g/kg at step 900 | 256 of 256, SP and DP |
| `ss11` | `irain=1`, `ndcnst=100`, as in `les_SCT_SS11` | stratocumulus, qc up to 1.1 g/kg; only weak drizzle, qr up to 1e-4 g/kg (steps 1200, 4800) | 128 of 128, SP and DP |
| `rico_irain1` | RICO with `irain=1`, `ndcnst=70` | real rain: qr up to 0.46 g/kg (steps 2881, 2890, 2980) | 192 of 192, SP and DP |

- **The switch for Seifert-Beheng is `irain`, not `iautoc`.** `irain=0` is Khairoutdinov-Kogan. Morrison never reads `iautoc` (it belongs to the
  Goddard scheme). Among the stock cases only SS11 sets `irain=1`; BOMEX and RICO do not set it and get 0.
- `ihail` changes constants in `GRAUPEL_INIT` only.
- With `radopt=2` the routine also returns the effective radii `effc effi effs` (m). It does not write their halos, which keep CM1's start
  value of 25e-6.
- `ss11` is the Sandu and Stevens transition case on 64x64x160 points (100 m x 20 m, top 3.2 km, dt 3 s) instead of 256x256x585 at 35 m x 5 m. It is
  a test of the code paths, not of the physics. The dycore validator of PR 4 does not have `testcase=16`.

## Moving domain (`imove=1`)

MAGPIE moves the grid with the wind. `rico_mv100` and `rico_mv50` are `rico_sfc3c` (RICO, `sfcmodel=3`, Charnock) with `imove=1`, `umove=-9.9`,
`vmove=-3.2` m/s, on dx = 100 m and 50 m. Fixed translation only: at `78c10fc` nothing follows the mean wind
(`do_adapt_move` tracks a vortex centre).

| What reads `umove`, `vmove` | Where | Checked by |
|---|---|---|
| base-state and geostrophic wind, shifted once (fix A5) | base.F 3485-3547 | state 0: `u0 v0 ug vg` are exactly one (`umove`, `vmove`) below those of `rico_sfc3c` |
| Coriolis and large-scale pressure gradient | solve1.F 587-610 | `s1`, states |
| ground-relative wind for the surface layer and drag | turb.F 279 | `s3`, `sgs`, turbulence replay |
| translation of the surface fields (`movesfc`, fix A6) | solve3.F 794-856 | `routine/movesfc` |
| swath of the maximum wind | solve3.F 862- | `sws` is not dumped |
| nudging, no-slip and free-slip walls, terrain, parcels | several | not tested (off) |

Advection itself uses the grid-relative wind and has no `imove` term. The periodic boundaries do not know about `imove` either.

`solve3` calls `movesfc` for `znt ust hfx qfx qsfc tsk tmn tslb` (if `sfcmodel` is 2, 3 or 4) and for plane 2 of `rain`, the accumulation that moves
with the ground. `in/` and `out/` of `routine/movesfc` hold these fields just before and after.

- The scheme is the model's WENO (order from `hadvordrs`) upwind for `-umove`, three RK steps. Each field has its own weight epsilon, 1e-18
  times 1e-4 (`znt`), 1 (`ust`), 100 (`hfx`), 1e-6 (`qfx qsfc`), 200 (`tsk tmn tslb`), 10 (`rain`). The product is taken in the default real and then
  widened to double.
- **Sub-steps (A6):** `cmove = dt*(|umove|/min_dx + |vmove|/min_dy)`; above 1 the step is split into `ceiling(cmove)` parts. `mv100` has 0.655 (one
  step) and `mv50` 1.31 (two). At 20 m spacing the surface needs sub-steps as soon as dt exceeds 1.5 s.
- A direction with a speed of 0.01 m/s or less is skipped.
- **Every stage ends in `max(0, ...)`, also for the signed fluxes.** A negative `hfx` becomes 0. Over water this has no effect, because
  `SFCLAYREV` recomputes the fluxes and reads the old `hfx` only over land (sfclayrev.F 529). Our cases have no negative flux.
- `ustm` and `mol`, which the surface layer also carries from step to step, are not moved.
- Only owned points are written. The surface-layer code fills the halos later.

`replay/replay_movesfc.exe` runs on one rank from the merged dumps of all ranks, so a match also shows that the decomposition does not matter. All
steps are bit-identical: 1 100 2881 2890 2980 for `mv100` and `mv50`, 1200 4800 for `ss11`, SP and DP. The turbulence replay gives
320 of 320 for each of the four RICO runs, and `cm1k_validate` (PR 4) 205 of 205. In SP, 1 and 64 ranks agree at step 100 (`mv50`, `ss11`).

## Radiation (RRTMG)

`radopt=2`, `dtrad=60`. `radiation_driver.F` is called after `solve3` and after the state dump of the step, so the heating it returns is in the
**next** state dump and acts from the next step on. There is one call at the start (step 0), then one every 60 s of model time: with dt = 5 s in
steps 12, 24, 36, ...

| Case (SP and DP) | Steps | What it tests |
|---|---|---|
| `rico_radday` | 12 2880 2976 | clear; cloudy near local noon (cosine of the zenith angle 0.72) |
| `rico_raddusk` | 12 2880 2976 | clear by day; cloudy at night, longwave only |
| `rico_radset` | 0 360 372 384 | start-up call; last call before sunset, first two after it (fix A7) |
| `ss11` | 1200 4800 | stratocumulus; background above the top from `input_sounding` (fix A3); 160 levels |

`routine/rrtmg/step_N` has four directories:

- **`in`**: every argument of `RRTMG_LWRAD` and `RRTMG_SWRAD`, named after the dummy arguments: `p8w p3d pi3d dz8w t3d t8w rho3d cldfra qv..qg o30 effc effi
  effs`, surface fields, `coszen`, dates, switches. Also `p_top` (argument of `rrtmg_lwinit`), the background column `pbg tbg qbg` if
  `nbg > 0`, and the old values of all outputs.
- **`lw`**, **`sw`**: what the two routines return: heating rates (K/s), also clear-sky, and top and surface fluxes (W/m2).
- **`out`**: the four heating rates after the conversion for `eqtset=2`, as the model uses them.

2-D fields have no halos. The driver's own preparation (interface pressure, cloud fraction, sun angle) is not replayed: test it with the state
dump of the same step as input and `in` as output.

**For the port:**

- Columns do not depend on each other, also in the random cloud sampling (McICA, `irng=0`, maximum-random overlap). But columns with the same
  seed get the same samples, and in SP that is common (report 07).
- **The random numbers are seeded from the fractional part of the pressure (Pa) in the lowest four layers.** One changed last bit in `p3d` gives other
  cloud samples in that column. So compare the routine on identical inputs. Between SP and DP, or after a DP drift, only clear columns and
  averages are comparable.
- **The longwave column is much deeper than the model.** It is filled up to the top of the atmosphere with layers of about 4 hPa:
  `nlayers = kme + nint(p_top/4 hPa) - 1`. RICO, with its top at 632 hPa, has 258 layers for 100 model levels; `ss11` has 334 for 160. Cost and
  memory per column follow `nlayers`, which comes from the base state and is the same for all columns. The shortwave adds only one layer.
- Layer pressure `p3d` and interface pressure `p8w` are separate inputs (model and hydrostatic); do not derive one from the other.
- `radiation_driver` must zero `gsw` and `glw` before the call: at night the shortwave routine does not write `gsw`. All other outputs are
  written in every owned cell, day and night (tested with `REPLAY_POISON=1`). Levels `0` and `nk+1` are never written.
- Constants: RRTMG uses CM1's `cp` and `g` (fix A4).
- Not in the data: profiles of the fluxes, ice clouds, snow or sea ice, land, aerosol, other overlap options.

`replay/replay_rrtmg.exe <step dir> <out dir>` needs `RRTMG_LW_DATA` and `RRTMG_SW_DATA` in the working directory. Replays are bit-identical for every rank,
step and stage: 576 comparisons each for `radday` and `raddusk`, 768 for `radset`, 384 for `ss11`, in SP and in DP. The turbulence replay (192
each for `radday` and `raddusk`) and `cm1k_validate` agree as well; the latter starts at `s1`, so it did not test the radiative heating term
in `solve1` (fix A2) here. It does on `s1` of steps 361 and 373 of `rico_radset` (report 07). In SP, 1 and 64 ranks agree at step 13 of `rico_radday`.

### Tables in double precision

The two table files hold big-endian **4-byte** reals. A DP build reads them into 8-byte arrays, runs past the first record and stops ("error
reading RRTMG_LW_DATA"). The oracle's DP runs use copies made by `rrtmg_tables_dp.py`, in which each value is promoted exactly; the one
integer per shortwave record (`layreffr`) stays 4 bytes. DP results therefore have 4-byte coefficients. A port should read the original files and
promote.

### The WRF stubs (trap 11 of the port brief)

RRTMG comes from WRF and calls WRF's parallel and message routines. CM1 replaces them in `module_ra_etc.F`:

| Stub | What it does | Effect |
|---|---|---|
| `wrf_dm_on_monitor()` | `.true.` on every rank | every rank takes the "only the root does this" branches |
| `wrf_dm_bcast_*` | nothing | no broadcast; none is needed, because every rank did the work itself |
| `wrf_debug(level, text)` | prints if `level <= wrf_debug_level`, which is 0 | the calls in RRTMG (levels 100, 150) are silent |
| `wrf_error_fatal` | prints, then `STOP 'wrf_abort'` | **no `MPI_Abort`, and exit code 0** |

Call sites:

- `module_ra_rrtmg_{lw,sw}.F`: the `rrtmg_{lw,sw}lookuptable` routines choose a unit, open the file, read 16 and 14 records and close it, each
  behind `IF (wrf_dm_on_monitor())`. The other such branches only guard messages. The `DM_BCAST` macros are commented out.
- `module_ra_etc.F` 880-: `read_CAMgases` is compiled but only called with `CLWRFGHG`, which is not defined. It would call `wrf_debug(0, ...)`, which
  prints two strings that were never set.
- Thompson, the radar module, GFDL and ocean mixed-layer codes also call the stubs; our cases do not use them.

Result: **the stubs are correct but do not scale, and errors are hidden.**

1. Every rank opens and reads both files (1.5 MB) at start. That is harmless on 64 ranks, but not on thousands of GPUs. The port should
   read on one rank and broadcast.
2. If a stub were "fixed" to be true only on the root, the tables on all other ranks would stay unset, because the broadcasts do nothing.
   The two must change together.
3. After a fatal error in RRTMG the job ends with exit code 0 (seen in the DP run with the 4-byte tables), so a script or a job chain takes it for a
   success. If only some ranks fail, nothing stops the others. Check for "Program terminated normally" in the log, as `rrun.sh` does.

## Seed ensembles (BOMEX 6 h, RICO 24 h)

Full-length runs of the stock namelists, for the statistical tests (the C++ run
against the spread of the Fortran). Results: `docs/reports/00_fortran_ensembles.md`.

- **Seeding in CM1.** `init3d.F` fills the random generator with one fixed seed,
  and there is no namelist option (`use_truly_random_pert` uses the clock, so
  it cannot be repeated). Every rank draws the numbers of the whole domain, so
  the perturbation does not depend on the rank count.
- **The hook** (`cm1seed.patch`, 20 lines in `init3d.F`): the environment variable
  `CM1_SEED_MEMBER` = 1, 2, ... changes the seed and skips the first 1000 numbers.
  Unset or 0 gives the stock numbers. It must have the same value on every rank.
- **Build:** `CM1_SRC=... bash build_seed.sh sp seed_sp`. No dump code.
- **Run:** `run/ens_run.sh <bomex|rico> <member> 64`. Only `ppnode` differs from the
  stock namelist (it must divide the rank count; no effect on results). After an
  interruption, run the same command again: it goes on from the last complete
  restart file, with `restart_reset_frqtim = .false.` so that the output times stay.
- **Statistics:** `ensemble_stats.py <case> OUT.nc MEMBER_DIRS... [--check NAME=DIR]`
  writes members, mean, standard deviation, minimum and maximum, and tests other
  runs against them. It needs only `cm1out_diag.nc` with the stock variable names.
  `plot_ensemble.py` draws the figure. Both need `module load python`.

To check a C++ run, use `--check cm1k=DIR`.
