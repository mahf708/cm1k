# Fortran oracle

The Fortran CM1 (cm1-ucla, r21.0, commit `78c10fc`) is the reference that cm1k is checked against, bit for bit.
This directory holds what is needed to rebuild the instrumented Fortran and every reference data set.
Where the data sets are: [docs/LOCATIONS.md](../docs/LOCATIONS.md).

| File | Purpose |
|---|---|
| `cm1dump.patch` | All source changes against cm1-ucla `78c10fc`: the dump code and its hooks. No change to the model's arithmetic |
| `set_makefile.py`, `env_cpu.sh`, `build.sh` | Perlmutter GNU flags for single (SP) and double (DP) precision, modules, full build |
| `run/rrun.sh` | One run: namelist edits (more with `EXTRA="sfcmodel=3 set_flx=0"`), dump settings, launch |
| `run/replay_all.sh`, `replay/` | Call one Fortran routine again from its dumped inputs and compare with its dumped outputs |
| `cmpdump.py` | Compare two state or stage dumps on the global grid (any rank counts) |
| `cmproutine.py` | Compare two per-routine directories |
| `globaldump.py` | Assemble the state and stage dumps of a multi-rank run into the layout of a one-rank run |
| `cold_case.py` | Cools a `.s3` stage and adds ice, to test the ice branches of the stability function with `replay_turb.exe` |
| `run/replay_turb.sh`, `replay/gen_turb.py` | The same check for the surface layer and subgrid turbulence |
| `mergedump.py` | Merge the per-rank Morrison dumps into one global directory without halos |
| `maxima.py` | Domain maxima of chosen fields |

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
- `rrun.sh` reads namelists from `$CM1PORT/cm1-ucla`.

## Run

`rrun.sh <case dir> <bomex|rico|dyn|dynz|supercell> <build> <ranks> <steps> <routines|-> <routine steps|-> [state steps|-] [stage steps]`,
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
| Dynamics only | `dyn_sp_n1 dyn oracle_sp 1 100 - - 0,1,2,10,100 1,2,10,100` (`dynz`: stretched z) |

`EXTRA="name=value ..."` in the environment changes further namelist entries. The supercell needs `output_format=2` and `restart_format=2`
(set by the script): CM1's GrADS output stops a DP run.

DP: the same with `oracle_dp`. "Dry" means before any cloud forms; moisture is on.

**What to expect.** SP results do not depend on the rank count. DP results do, at rounding level, because the dry-mass correction
(`apmasscon=1`) uses a global sum: compare DP runs with the same number of ranks, or check a tolerance.

## Dump settings (environment variables)

| Variable | Effect |
|---|---|
| `CM1_DUMP_DIR` | Output directory. Nothing is dumped unless it is set |
| `CM1_DUMP_STEPS` | Steps for the full state, e.g. `0,1,10` (at most 100); or `CM1_DUMP_EVERY=n` (default: every step) |
| `CM1_DUMP_STAGES` | Steps for the stage dumps |
| `CM1_DUMP_ROUTINES`, `CM1_DUMP_ROUTINE_STEPS` | Routines (now: `morrison`) and steps for the argument dumps |

## Format

```
<CM1_DUMP_DIR>/[rank_RRRR/]step_NNNNNN/                           state at the end of step N (0: initial state)
                           step_NNNNNN.<stage>/                   at a point inside step N
                           routine/morrison/step_NNNNNN/{in,out}/ arguments of one call inside step N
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
- With `imove=1`, `solve3` (795-) also advects `znt ust hfx qfx qsfc tsk tmn` with `movesfc`, but not `ustm` and `mol`. These cases have `imove=0`.
- **Not tested:** land, the neutral regime, `isftcflx=1,2`, the 2.85e-3 m limit on `znt`, `imove=1`, RRTMG fluxes, `testcase=16,17`.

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
**Not tested:** hail (`ihail=1`), `iautoc=1`, prognostic droplet number, and the droplet numbers of the LES cases together with ice.
