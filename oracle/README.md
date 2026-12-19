# Fortran oracle

The Fortran CM1 (cm1-ucla, r21.0, commit `78c10fc`) is the reference that cm1k is checked against, bit for bit.
This directory holds what is needed to rebuild the instrumented Fortran and every reference data set.
Where the data sets are: [docs/LOCATIONS.md](../docs/LOCATIONS.md).

| File | Purpose |
|---|---|
| `cm1dump.patch` | All source changes against cm1-ucla `78c10fc`: the dump code and its hooks. No change to the model's arithmetic |
| `set_makefile.py`, `env_cpu.sh`, `build.sh` | Perlmutter GNU flags for single (SP) and double (DP) precision, modules, full build |
| `run/rrun.sh` | One run: namelist edits, dump settings, launch |
| `run/replay_all.sh`, `replay/` | Call one Fortran routine again from its dumped inputs and compare with its dumped outputs |
| `cmpdump.py` | Compare two state or stage dumps on the global grid (any rank counts) |
| `cmproutine.py` | Compare two per-routine directories |
| `mergedump.py` | Merge the per-rank Morrison dumps into one global directory without halos |
| `maxima.py` | Domain maxima of chosen fields |

## Build

```bash
export CM1PORT=/path/to/work        # builds go to $CM1PORT/build, runs to $CM1PORT/runs/routine
export CM1_SRC=/path/to/cm1-ucla    # default: externals/cm1-ucla (private submodule); never modified
oracle/build.sh sp oracle_sp        # about 5 min; also builds replay/replay_morrison.exe
oracle/build.sh dp oracle_dp
```

- Run from a compute node or with `nice` on a login node (`NPROC` sets the number of jobs).
- gfortran 14.3 (PrgEnv-gnu 8.7.0), cray-mpich 9.1.0, parallel netCDF 4.9.2.3. `-O2 -march=native -ffp-contract=off`.
- DP adds `-fdefault-real-8 -fdefault-double-8`, maps the MPI real types to 8 bytes, and maps the 4-byte kind that RRTMG
  longwave hard-codes to the default real.
- `rrun.sh` reads namelists from `$CM1PORT/cm1-ucla`.

## Run

`rrun.sh <case dir> <bomex|rico|dyn|dynz> <build> <ranks> <steps> <routines|-> <routine steps|-> [state steps|-] [stage steps]`,
inside an allocation (it calls `srun`; in the CPU pool it uses `$POOL_NODES`). It starts from the cm1-ucla `les_ShallowCu` (BOMEX,
128×128×75) or `les_ShallowCuPrecip` (RICO, 128×128×100) namelist and changes only `adapt_dt=0` (fixed dt: 3 s, 5 s), `timax`,
`tapfrq`, `rstfrq` and `ppnode`; the difference is kept in `namelist.diff`.

| Reference | Command after `rrun.sh` |
|---|---|
| BOMEX dry | `ref_sp_n16 bomex oracle_sp 16 100 - - 0,1,10,100` |
| RICO dry | `ref_sp_n16 rico oracle_sp 16 100 - - 0,1,10,100` |
| BOMEX cloudy | `o_bomex_sp_n16 bomex oracle_sp 16 1300 morrison 1201,1210,1300 1200,1201,1210,1300 1201,1210,1300` |
| RICO cloudy, with rain | `o_rico_sp_n64 rico oracle_sp 64 2980 morrison 2881,2890,2930,2980 2880,2881,2890,2980 2881,2890,2980` |
| Dynamics only | `dyn_sp_n1 dyn oracle_sp 1 100 - - 0,1,2,10,100 1,2,10,100` (`dynz`: stretched z) |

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
The reference cases are warm: no ice, snow or graupel is present, so **the ice processes are not tested by these data**.
