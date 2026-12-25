# Cases from the E3SM case library

The [E3SM case library](https://github.com/E3SM-Project/scmlib/wiki/E3SM-Intensive-Observation-Period-Case-Library) keeps the initial state and forcing of
each case in one netCDF file (`<CASE>_iopfile_4scam.nc`). `scripts/iop/iop2cm1k.py` turns such a file into the text files that cm1k reads
(`&param23`, formats in [MAGPIE.md](MAGPIE.md)). The model has no reader of its own for them. Needs Python with numpy, and netCDF4 or scipy.

```bash
python3 scripts/iop/iop2cm1k.py MAGIC_iopfile_4scam.nc --sst-file SCM_MAGIC_15A_sst_v0.3_2013-07-20-13UTC.nc \
        --start 2013-07-21T05:30 --hours 78 --top 6100 --nudge-uv 3 \
        --namelist base.input --out case/
cm1k_run case/namelist.input --out run/
```

`--namelist` takes a namelist with grid, physics and output, and appends the groups that depend on the file (`iop.nml`): length, date, place, `fcor`, switches.
A value that comes later in a namelist replaces an earlier one.

| Choice | Options |
|---|---|
| Vertical advection | `--advection horizontal` (default): `divT`, `divq`, and `omega` as subsidence. `total`: `divT3d`, `divq3d` (or `divT` + `vertdivT` and so on), no subsidence. `none`: `omega` only. `--no-subsidence`; `--omega-scale 100` for a file with hPa/s |
| Coriolis force | `--geostrophic none` (default: `fcor = 0`), `file` (`u_ls`, `v_ls`), `wind` (`u`, `v`) |
| Nudging of the domain mean | `--nudge-uv H`, `--nudge-tq H` (hours), `--nudge-tq-above Z1 Z2` |
| Surface | `Tg`, `--sst-file` or `--sst`; `--fluxes` writes `sfcflux_tv.dat` from `shflx` and `lhflx`; the base namelist must then have `isfcflx = 1` and `sfcmodel = 5`, or `sfcmodel = 1` with `set_flx = 1` ([MAGPIE.md](MAGPIE.md)) |
| Surface pressure | `--surface-pressure`: the domain mean follows `Ps` (`do_ps_tv`, [STATE.md](STATE.md)) |
| Moving column | `--track FILE`, lines `2013-07-21T05:30 lat lon`: the sun is seen from there (`do_sun_tv`). The file's own position still gives `fcor` and the SST |
| Cloud at the start | `CLDLIQ` in the file, or `--liquid` if its T and q are theta_l and total water (DYCOMSrf01): sets `snd_thl_qt = 1` |
| Steady forcing | `--steady`, or a file with one time |
| Added tendencies | `--extra FILE`: height, K/day and, if wanted, g/kg/day |

The case scripts of the library (`DPxx_SCREAM_SCRIPTS`) say which of these a case uses: `iop_dosubsidence`, `iop_coriolis`, `iop_nudge_uv`, `iop_nudge_tq`.

## Conventions

- **Height** comes from the pressure levels and the virtual temperature of the file at each time, with cm1k's constants. Levels below the ground are left
  out. Below the lowest level theta, vapour and wind are constant in the forcing and targets, and `omega` falls to 0 at the ground; the wind of the start is extrapolated
  there by cm1k.
- **w** = -omega/(rho g). **theta tendency** = `divT`/Exner function. **Vapour:** `q` is taken as specific humidity; `qv` = q/(1-q), its tendency `divq`/(1-q)².
- **Forcing and targets** are written every 20 m up to 1 km, then every 2% of the height, up to `--top`. `input_sounding` keeps the file's own levels
  to its top, because the radiation uses the part above the model.
- **Time** is linear between the times of the file. The run must lie inside them.
- **Tops of the files:** GATEIDEAL ends at 17.3 km, and its `omega` is zero. Its `divT` already holds the radiative cooling
  (GATE thread, from Fig. 1a of Khairoutdinov et al. 2009): run it without a radiation scheme.
- **Not settled:** whether `q` is specific humidity (EAMxx uses it unchanged) or mixing ratio (some file headers). It matters by 1% of the vapour.
- **Against EAMxx:** it holds each record until the next one, cm1k interpolates in time. For MAGIC this adds up to at most 0.10 K and 0.11 g/kg in 78 h.
- **Model top:** subsidence brings in air there (`fix_top_subsidence`, on by default): with `--nudge-uv` or `--nudge-tq` that of `lsnudge_tv.dat`, so `--top` must be at least one level above the model top.
- **Surface pressure:** the closed top keeps the air mass, so the pressure drifts when the column warms or cools. MAGIC was 9 hPa too low after 12 h, which
  makes the same theta colder and the cloud thicker. `--surface-pressure` holds it to the file. Compare the two in any run longer than a few hours.
- **Not checked:** units that a file states wrongly. Compare the summary that the script prints with the paper of the case. The two GOAMAZON pulse files
  seem to hold `omega` in hPa/s, labelled Pa/s (GoAmazon thread, 24 December 2026).
- Missing values, a file that ends too low or too early, and wrong units stop the script. Nothing is extrapolated upward.

Tests: `scripts/iop/test_iop2cm1k.py`, an isothermal atmosphere with known answers.
