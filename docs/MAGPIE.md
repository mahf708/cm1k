# The MAGPIE composite case (`testcase = 17`)

Trade-wind cumulus near Barbados, August 2023. The code to run it is in this repository. **Its input files are not:** the initial
profiles, forcing, nudging and namelist are unpublished and stay in the private repository `mchinita/CM1_ASR_CPs`, folder
`cm1r21.0/run/config_files/les_MAGPIE_composite/`. Ask Maria Chinita (`mchinita`) for access. Do not commit these files, or numbers
from them, to this repository, its issues, CI or anything else that is public.

## The private directory

| File | What it holds | Read if |
|---|---|---|
| `namelist.input` | settings | always |
| `input_grid_z` | heights of the scalar levels, m | `stretch_z = 3` |
| `input_sounding` | surface pressure (hPa), theta (K), vapour (g/kg); then z (m), theta, vapour, u, v (m/s) | `isnd = 7` |
| `lsforce_tv.dat` | large-scale forcing | `do_lsforce_tv` |
| `lsnudge_tv.dat`, `lsnudge_tv_rate.dat` | nudging targets and rates | `do_lsnudge_tv` |
| `sst_tv.dat` | surface temperature, K (optional) | `do_sst_tv` |

```bash
P=/path/to/private/magpie                       # outside every git repository
umask 077; mkdir -m 700 -p $P                   # readable by you alone
cp <clone of CM1_ASR_CPs>/cm1r21.0/run/config_files/les_MAGPIE_composite/* $P/
export CM1K_RRTMG_DATA_DIR=<dir with RRTMG_LW_DATA and RRTMG_SW_DATA>
mkdir -m 700 /path/to/private/run
cm1k_run $P/namelist.input --input-dir $P --out /path/to/private/run --set pert_ztop=<height>
```

`pert_ztop` (m) is the height up to which the start is perturbed. The Fortran has a default for this case; cm1k has none and stops without
it. The value is in the Fortran's `README.namelist`, under `pert_ztop`.

`--input-dir DIR` (or `&cm1k input_dir = 'DIR'`) names the only place where cm1k looks for these files; without it, it looks next to the
namelist. A file that is missing, unreadable or empty stops the run with its path. A file with an error stops it with the line number
and the kind of error, never with what the line holds.

**The output is private too.** Statistics, profiles (`thb_ntv`, `ntv_tgt_*`, `ntv_rate_*`, `ug`, `wprof` ...), snapshots, restart files
and dumps contain the initial profiles, the forcing or the targets. `cm1k_run` does not set permissions: use `umask 077`.

**Before a push**, from the repository root:

```bash
python3 scripts/check_private_inputs.py $P --public <clone of cm1-ucla>    # every file and commit that origin/main does not have
```

It fails on a copy of a private file, on rows of its profiles (also rounded), and on binary files, which it cannot read. It lists namelist
settings for review. It is a safety net, not a proof: read the diff as well.

## File formats

As in `lsforce_tv.F`. Items are separated by blanks, tabs or commas. Times are seconds since the start of the run (`mtime`), not of a restart.

```
<title>
<nz> <nt>
z wls thl_adv qt_adv u_adv v_adv ug vg
<time 1>
<z 1> <7 values>
...
<z nz> <7 values>
<time 2>
...
```

| File | Columns after `z` | Units |
|---|---|---|
| `lsforce_tv.dat` (nt >= 2) | `wls thl_adv qt_adv u_adv v_adv ug vg` | below |
| `lsnudge_tv.dat` (nt >= 2) | `th qv u v` | K, kg/kg, m/s, m/s |
| `lsnudge_tv_rate.dat` (nt = 1) | `rate_th rate_qv rate_u rate_v` | 1/s, not negative |
| `sst_tv.dat`: title, `nt`, `t tsk`, then one line per time | | s, K |
| `sfcflux_tv.dat`: title, `nt`, `t shflx lhflx`, then one line per time | | s, W/m2, W/m2 (positive upward) |

`lsforce_tv.dat`: `wls` is the subsidence (m/s, negative downward), `thl_adv` (K/s) and `qt_adv` (kg/kg/s) go to theta and vapour, `u_adv` and
`v_adv` are m/s2, `ug` and `vg` the geostrophic wind (m/s). All winds are relative to the ground; cm1k subtracts `umove` and `vmove`.

`sfcflux_tv.dat` is read with `do_sfcflux_tv = .true.` in `&param23`, which is not in CM1. It needs `sfcmodel = 5` (friction velocity from similarity theory, with the
roughness `cnst_znt` or that of `lu0`) or `sfcmodel = 1` with `set_flx = 1`, and `testcase` 0 or 17 ([report 20](reports/20_lba.md)).

Made-up examples, linear in height, are in `tests/share/tv/`; `sfcflux_tv.dat` in `tests/share/shells/`.

- **Height:** linear, once, in double precision; no extrapolation. A file must reach from the lowest to the highest scalar level.
- **Time:** linear between two times of the file, at the start of each step for forcing and targets, at its end for the SST and the surface fluxes. At a time of the file, exactly
  its profile. The file must cover the run up to `timax`, or the run stops at the start.
- **Nudging:** `-rate (<X> - target)`, the same at all points of a level, with the domain mean `<X>` at the start of the step. A run stops if the
  largest rate times the time step exceeds 1. With nudging, `irdamp = 1` becomes 2: the damping layer pulls to the domain mean, not to the initial state.
- **Restart:** nothing of the files is stored but a checksum, and a changed file gives a warning. `do_lsforce_tv` cannot be
  switched off at a restart. With `--write-now`, the nudging profiles written before the first step are zero and the forcing and targets are those of the coming step.

## Compare with the Fortran

Needs access to `cm1-ucla` and to the input files. Reference commit: `cm1-ucla` `b72a59e` (main, 25 December 2026); the comparisons before that date are with `a80574e`.

```bash
export CM1_ASR_SRC=<clone of cm1-ucla> MAGPIE_DIR=$P
export FC=mpif90 NETCDF_DIR=/usr                                     # defaults: ftn, /usr
oracle/build_asr.sh sp /path/to/private/f_sp                         # adds the dump hooks in a copy; dp: exact sums as well
mkdir R; cp $CM1_ASR_SRC/cm1r21.0/run/{LANDUSE.TBL,RRTMG_LW_DATA,RRTMG_SW_DATA} R/     # for dp: oracle/rrtmg_tables_dp.py <run dir> R
CM1_RUN=R CM1_DUMP_ROUTINES=rrtmg,movesfc CM1_DUMP_ROUTINE_STEPS=0,1,2,12 \
  oracle/run/magpie_ref.sh /path/to/private/ref /path/to/private/f_sp/run/cm1.exe 1 12 2.0 0,1,2,11,12 1,2,12 +pert_ztop=<height>
cd /path/to/private/ref; ln -s dump/routine/rrtmg dump/routine/movesfc .
cm1k_validate . init --tol 0;  cm1k_validate . stages 1 2 12 --tol 0;  cm1k_validate . rad 0 --tol 0;  cm1k_validate . run 1 2 12 --init --tol 0
```

`FILES=<dir>` replaces some of the private files, for example with forcing that changes during the run. Results: [report 17](reports/17_magpie.md).

## What differs from the Fortran

- Since `cm1-ucla` `c07c3ce` the Fortran always fills negative condensate from the vapour. In cm1k that is `fix_clip_water = 1` (`&cm1k`), on by default;
  `cm1k_validate` sets 0 for older references.
- Since `cm1-ucla` `b72a59e` the adaptive step always limits the sum of the Courant numbers; in cm1k `cfl_sum` (`&param2`), on by default. The Fortran has no
  such name and stops on it. `cfl_sum = 0` gives the step of older references.
- The domain means behind the nudging and the damping are exact sums, so that they do not depend on the ranks. In single precision the Fortran gets the same
  means in every comparison made; in double precision the last bits differ unless the Fortran is built with exact sums (`build_asr.sh dp`).
- The high-frequency output (`hifrqfrq`, `hf_*`; [STATE.md](STATE.md)) has no slices of `dbz`, no compression and no rounding (`output_hf_quantize`). It holds the same bits as the
  Fortran's in double precision; in single precision the parcel's CAPE, CIN, LCL and LFC, `cref` and `tcwp` differ by rounding.
- Not ported, and refused: `do_lsforce`, `do_qrfrc`, `rad_clearsky`.
- `do_lsforce_tv` works with `testcase` 0 or 17 only, as in the Fortran. Cases from public data use 0; it takes radiation and `snd_thl_qt` too.
- cm1k has no reader for the Fortran's restart files. It starts from the initial state, or from its own restart files.
