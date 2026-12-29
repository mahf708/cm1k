# State, fields and how a component plugs in

The contract between the dynamical core and everything else (microphysics,
turbulence, surface, radiation, I/O). Stable since 19 Dec 2026: additions are
fine, changes to what is here get a worklog entry. The code is in
`src/cm1k/share/cm1k_state.hpp`, `share/cm1k_config.hpp`,
`driver/cm1k_process.hpp` and `driver/cm1k_model.hpp`.

## Arrays

All arrays are `FArray<Rank>` of `Real` with the Fortran's bounds, i fastest.
For a rank that owns `ni x nj x nk` points: `ib = -2`, `ie = ni+3`, `jb = -2`,
`je = nj+3` (three halo points) and `kb = 0`, `ke = nk+1` (one ghost level).

| Stagger | Example | Bounds | Owned points |
|---|---|---|---|
| C (cell centre) | `tha` | `ib:ie, jb:je, kb:ke` | `1:ni, 1:nj, 1:nk` |
| U (west face) | `ua` | `ib:ie+1, jb:je, kb:ke` | `1:ni+1, 1:nj, 1:nk` |
| V (south face) | `va` | `ib:ie, jb:je+1, kb:ke` | `1:ni, 1:nj+1, 1:nk` |
| W (lower face) | `wa`, `tkea` | `ib:ie, jb:je, kb:ke+1` | `1:ni, 1:nj, 1:nk+1` |

Water species are the last index of one 4-d array, `q(i,j,k,n)`,
`n = 1..numq`. These arrays may pass 2^31 elements: index them with `q(i,j,k,n)`
or take one species, never `Kokkos::subview` or `q.view()(...)` (Kokkos indexes
GPU views with 32 bits; see report 03). `Config` holds `nqv`, `nqc`, the liquid range `nql1:nql2`, the
ice range `nqs1:nqs2` and the names. `species(q, n)` gives one species as an
`FArray3`; it shares the data and must not outlive `q`.

| `ptype` | Species, in order |
|---|---|
| 0 | qv |
| 1 (Kessler; the order only, the scheme is not ported) | qv qc qr |
| 5 (Morrison) | qv qc qr qi qs qg nci ncs ncr ncg |
| 6 (saturation adjustment, no rain, no fall speed) | qv ql |

There is no terrain, so grid metrics and base state are **columns**
(`FArray1`): the Fortran's `th0(i,j,k)` is `th0(k)`. `dx` and `dy` are uniform
(`uh = vh = uf = vf = 1`, also written `ruh`, `rvh`, ... in the Fortran: drop
them).

## Prognostic fields

| Field | Meaning | Units |
|---|---|---|
| `ua va wa` / `u3d v3d w3d` | velocity | m/s |
| `tha` / `th3d` | potential temperature minus `th0` | K |
| `ppi` / `pp3d` | Exner function minus `pi0` | 1 |
| `qa` / `q3d` | mixing ratios; number per kg of dry air | kg/kg; 1/kg |
| `tkea` / `tke3d` | sub-grid TKE (only if `sgsmodel = 1`) | m2/s2 |
| `rho`, `prs` | **dry-air** density, pressure | kg/m3, Pa |
| `rr`, `rf` | 1/`rho`; `rho` at w levels | |
| `ppx` | `pp3d` plus divergence damping | 1 |
| `qpten qtten qvten qcten` | microphysics tendencies of the last step (`ptype >= 1`) | per s |

The "a" arrays are time level n. The "3d" arrays are being advanced; after the
last RK stage they are at n+1.

## One time step (`Model::step`)

| # | Call | Fortran | What physics may do |
|---|---|---|---|
| 0 | `Process::prepare` | before solve1 | what holds for the whole step, such as forcing at this time |
| 1 | `Dyncore::begin_tendencies` | solve1 | |
| 2 | `Process::add_tendencies` | solve1 | read "a" arrays; **add to** `ten().uten1 vten1 wten1 thten1 qten tketen` |
| 3 | `Dyncore::end_tendencies` | solve1 | (`ppten` from the tendencies, plus last step's microphysics) |
| 4 | `Dyncore::advance` | solve2 | |
| 5 | `Process::adjust` | microphysics in solve2/mp_driver | update `th3d q3d pp3d rho prs` in place on **owned points** |
| 6 | `Dyncore::finish` | solve3 | (halos, "3d" to "a", `rr`, `rf`, the next `qpten` etc.) |
| 7 | `Process::diagnose` | sfc_and_turb, radiation, diagnostics | read "a" arrays at n+1; store own fields for the next step |

Microphysics: at step 5 the previous step's `qpten qtten qvten qcten` have been
taken out again, and those arrays hold the values before microphysics.
`finish()` forms the new tendencies from the difference, so a scheme only
updates `th3d q3d pp3d rho prs` and never touches them.

Do not write `u3d v3d w3d tke3d` in step 5: their halo messages are in flight.
They may be read on owned points (Morrison reads `w3d`).

Transport and mixing skip levels where a water species is zero everywhere. Code that writes
to `qa` and `q3d` between two steps (a test, an initial bubble) must call `Dyncore::refresh_levels()` after it.

## Which halo points are valid

In steps 2 and 7 ("a" arrays). "Faces" means the halo without its corners.

| Field | Valid beyond the owned points |
|---|---|
| `ua`, `va`, `wa` | one layer, faces (and `0`, `ni+2` / `nj+2` along the stagger) |
| `tha ppi qa tkea` | one layer, faces |
| `rho rr rf` | one layer, with corners |
| `ppx` | one layer, faces |
| `prs` | none |

The dynamics does not fill ghost levels `k = 0` and `nk+1` of cell-centred
fields. In step 5 no halo point is valid. A component that needs more points owns a
`HaloExchange` for them (below) and does not rely on leftovers.

Faces on a rank boundary (`u` at `ni+1`, `v` at `nj+1`) exist on both ranks and
are never exchanged: compute tendencies there on both, from the same inputs.

## Surface layer and sub-grid turbulence

`Surface` (bbc = 3) and `Sgs` (`sgsmodel`: 1 TKE, 2 Smagorinsky) run in step 7, in this order, and
`Sgs` adds its tendencies in the next step 2. Registered fields, Fortran names:

| Field | Meaning | Valid halo |
|---|---|---|
| `kmh kmv khh khv` | eddy viscosity and diffusivity at w levels, m2/s | `km`: one layer with corners; `kh`: faces |
| `t11 t12 t13 t22 t23 t33` | sub-grid stresses, kg/m/s2 | as the velocity tendencies need |
| `tkesrc` | buoyancy, dissipation and shear terms of the TKE equation (only if `sgsmodel = 1`) | none |
| `ust znt u1 v1 s1` (2-d) | friction velocity, roughness, lowest wind | one layer with corners |
| `tsk thflux qvflux hpbl psfc qsfc ...` (2-d) | surface state and fluxes | none |
| `rain`, `rain2` (2-d, from `MorrisonProcess`) | accumulated surface rain, cm. `rain2` exists if `imove = 1` and `output_rain >= 1`: it stays with the ground while the grid moves | none |

With `tconfig = 1`, `kmv` and `khv` are the same arrays as `kmh` and `khh`.
A Fortran state dump is written **before** `sfc_and_turb` of that step, so its
surface fields and K are one step old; cm1k's own dumps are written after it and
say so (`#after_diagnose` in `index.txt`). `Surface::initialize` runs the scheme
once for the first kind and not for the second.

## Radiation

`Radiation` (radopt = 2, RRTMG) runs in step 7 after `Surface` and before `Sgs`, at the
start and then every `dtrad` seconds. Its heating is added in step 2 of every step until the
next call. It reads `effc effi effs` of the microphysics and `tsk`. Registered fields,
Fortran names, no valid halo, kept in the restart file:

| Field | Meaning |
|---|---|
| `lwten swten` | heating, K/s, as `thten1` needs it (constant volume, before the Exner function) |
| `lwupt lwdnt lwupb lwdnb`, `swupt swdnt swupb swdnb` (2-d) | fluxes up and down, at the top of the atmosphere (`t`) and the surface (`b`), W/m2; with a `c` at the end: without clouds |
| `glw gsw olr lwcf swcf` (2-d) | longwave down and net shortwave at the surface, outgoing longwave, effect of clouds |
| `swddir swddni swddif`, `swdownc swddnic swddirc` (2-d) | direct, direct normal, diffuse; without clouds |

`rad_full_sun` (`&param11`, as in cm1-ucla since `e640474`) is 1 by default: the five shortwave bands that
stock RRTMG leaves dark under a model top below about 12 km get their sunlight (report 07). 0 gives stock CM1.
The hour angle counts `minute` and `second` of the start, as cm1-ucla does since `e640474`.

`rad_fixed_sza`, `rad_sza_deg`, `rad_fixed_solcon` (`&param11`, as in cm1-ucla `a80574e`): the sun stands still at this zenith angle (0 up to, not including, 90 degrees),
with this solar constant if it is above 0 (W/m2).
RRTMG needs a model top at 4.5 hPa or more. Its longwave part takes at least two layers above the top; CM1 would take one between 4.5 and 6 hPa, and divide by zero.

`CM1K_RRTMG_DATA_DIR` is where `RRTMG_LW_DATA` and `RRTMG_SW_DATA` are, if not in the working directory;
`CM1K_RRTMG_SCRATCH_GIB` limits the memory of a call.

## Settings that CM1 does not have

Give them with `cm1k_run --set name=1` or in the namelist group `&cm1k`, on which CM1 itself stops. All are off by default,
except `cfl_sum` (cm1-ucla `b72a59e`), `fix_free_slip`, `fix_calm_znt` (`1915afa`), `fix_cloud_start` (`f18f4d5`), `fix_clip_water` (`c07c3ce`), `fix_top_subsidence` (`95bec57`), and `fix_rad_heating`, `fix_rad_clouds` and `fix_first_dt` (`88627d6`), which cm1-ucla has
made its own behaviour (22 to 29 Dec 2026); set them to 0 for CM1's. A restart takes the value of the new run, also where that is only the default,
and prints a line if it differs from the file's: set the old value to continue an older run unchanged.

| Name | What it does |
|---|---|
| `cfl_sum` (`&param2`) | S, **on by default** with `adapt_dt = 1` since 26 Dec 2026 (cm1-ucla `b72a59e`): the time step keeps the larger of sqrt(Cx²+Cy²+Cz²) and (\|Cx\|+\|Cy\|+\|Cz\|)/S at 1. The default follows the order of advection: 1.10, 1.25 and 0.95 at orders 4, 5 and 6, the smallest if they differ, which is 0.87 of the sum above which linear theory finds the scheme unstable (1.26, 1.435, 1.09; also the largest value accepted). All numbers are in one table, `cfl_sum_limits` in `cm1k_config.cpp`. 0: CM1's rule before that, the root alone, under which the sum can reach 1.73 where the wind runs along the diagonal of the cells ([cm1-ucla 10](https://github.com/mchinita/cm1-ucla/issues/10)). **To continue an older series write `cfl_sum = 0`**: a restart of a run without the limit takes the default and says so in the log. It has the step of the old rule for one step more; with S below about 1.15 that step can trip the stop at a Courant number of 1.5. The Courant number in the output is the larger of the two. `cm1k_run` prints the rule in use, and the output files hold `cfl_sum`. With `adapt_dt = 0` nothing changes the step; the log has a warning, at most once in 100 steps, when the sum passes the unstable value (looked at every 10 steps; the Fortran looks at every step) |
| `fix_rad_heating` | **on by default** since 29 Dec 2026 (cm1-ucla `9b2dd8b`), `radopt = 2`: the heat capacity of `eqtset = 2` is per kg of dry air, and the heating now uses the mass of dry air with it. 0: the mass of dry air and vapour, as in all runs before that date: heating and cooling 1/(1+qv) of what the fluxes leave in a layer, 1% too little at 10 g/kg and 2% at 20 g/kg |
| `fix_rad_clouds` | **on by default** since 29 Dec 2026 (cm1-ucla `6bb2236`), `radopt = 2`: RRTMG gets the cloud water, ice and snow that the model holds, q rho dz. 0: 1+qv times as much, as in all runs before that date |
| `fix_first_dt` | **on by default** since 29 Dec 2026 (cm1-ucla `b3d799c`), `adapt_dt = 1`: the first step does not see the namelist `viscosity`, which is for DNS; with `sgsmodel = 0` no step does. 0: it does, as in all runs before that date. At dx = 20 m with 25 m2/s and `pr_num = 0.72` that held the step at 0.73 s. A restart of a run with `sgsmodel` above 0 does not depend on it |
| `rad_index_seeds` | random cloud samples from the column's number, not from its pressure (report 07) |
| `fix_swddni` | retired 22 Dec 2026: no effect but a warning, since `swddni` is bounded ([cm1-ucla 6](https://github.com/mchinita/cm1-ucla/issues/6)) |
| `tke_shear` | 1: shear production of sub-grid TKE as in CM1 r21.1 and r22.0 (viscosity at the w level times averaged squared strain); 0: as in r21.0 and cm1-ucla (stress times strain). `epst` in the output is the latter in both (report 04) |
| `smag_cs`, `smag_wall` | `sgsmodel = 2`: the Smagorinsky coefficient (0: CM1's 0.178); 1: length scale reduced near the ground, 1/(Cs l)² = 1/(Cs Δ)² + 1/(κz)². With 0.23 and 1 close to UCLA-LES as Matheou et al. (2011) ran RICO with it ("SMV"); `smag_cs` from 0.01 to 1; what still differs is listed in report 04 |
| `rain_fall` | Morrison, 1: the fall speed of rain is the one that belongs to `irain` (Khairoutdinov-Kogan or Seifert-Beheng), slower than Beard's for the smallest drops; evaporation, accretion and ice processes unchanged; 2: Beard's (1976) speeds at 283 K and 960 hPa averaged over the spectrum, for either `irain`, without a dependence on air density (shallow warm cloud); 1 and 2 keep Morrison's cap of 9.1 m/s times his density factor, and his speeds in rain evaporation and in collection by ice; 0: Morrison's 842 D^0.8 |
| `rain_vent` | Morrison, 0: rain evaporates by diffusion alone, as from drops at rest: the factor 0.78 + 0.308 Sc^(1/3) Re^(1/2) becomes 1. Default 1. Ventilation is half the evaporation at a mean volume diameter of about 0.17 mm |
| `weno_rain` | 1: mass and number of rain are advected as with `hadvordrs = 5`, `advwenos = 2`, whatever the order of the other scalars; needs `advwenos = 0` and Morrison. The statistic of the liquid water flux still uses the scheme of the other scalars |
| `drop_fall`, `drop_law` | Morrison: factor on the fall speed of cloud droplets (1); 1: droplets fall as the lognormal spectrum of testcase 5 (Ackerman et al. 2009) in any case (0) |
| `auto_fac`, `auto_nd` | Morrison, `irain = 0`: factor on autoconversion (1); the droplet number (cm-3) that autoconversion sees, 0: the actual one (0) |
| `ft_qt_fac` | `isnd = 15` (DYCOMS): factor on the total water above the inversion at the start (1); a restart keeps the profile it was started with |
| `fix_wdiff` | vertical diffusion of w with the vertical viscosity, if `tconfig = 2` ([report 04](reports/04_turbulence_surface.md)) |
| `fix_free_slip` | **on by default** (cm1-ucla `1915afa`): no stress at a free-slip boundary; 0 copies the stress of the next level (report 04) |
| `fix_clip_water` | **on by default** since 23 Dec 2026 (cm1-ucla `c07c3ce`), Morrison only: negative condensate is refilled from the vapour of its point, with the latent heat, before CM1's clipping (`pdefq`) makes water; 0: CM1's clipping alone, as in all runs before that date ([issue 41](https://github.com/mahf708/cm1k/issues/41)) |
| `fix_mp_rounding` | Morrison and `ptype = 6`: the end of the microphysics (temperature, pressure, theta) in double precision, stored in single. Without it single precision warms cloudy and rainy air a little every step, in the CM1 Fortran too ([report 02](reports/02_morrison.md)); 0 by default, no effect worth having in double precision |
| `fix_top_subsidence` | **on by default** since 25 Dec 2026 (cm1-ucla `95bec57`) where there is large-scale subsidence: 2 with `do_lsnudge_tv`, otherwise 1; 0: CM1's top, as in all runs before that date that did not set it. 1: large-scale subsidence brings in air of the start profile, continued one level above the top; condensate comes in as 0. CM1 has no inflow at the lid and takes the flux below the top level from the mean of the top two levels: vapour there only drifts, and with wind shear its differences grow, at up to \|w\|/(2 dz). RICO gets patches of vapour and false cloud in the top level after a day or more. Matters if the subsidence is not 0 at the top. 2: the air comes from the targets of `lsnudge_tv.dat` at the time (needs `do_lsnudge_tv`, and a file that reaches one level above the model top; the rates may be 0), for cases whose air aloft changes |
| `fix_water_mass` | the water that the dynamics makes is taken out of the vapour, at constant temperature and dry density, by one factor for the domain each time it reaches 1e-5 of the vapour. CM1 advects the mixing ratio with the base-state density and makes water worth 1 to 2% of the rain in deep convection ([report 18](reports/18_gate_rce.md)). `water_removed` (kg/m2 since the start) in `cm1out_stats.nc`; the remainder is in the restart files. Not with large-scale subsidence or `do_ps_tv` (it stops) |
| `fix_bomex_cooling` | `testcase = 3` only: the radiative cooling, -2 K/day up to 1500 m, falls to 0 at 3000 m as in Siebesma et al. (2003, Table B1); CM1 has 2100 m, the height at which the subsidence ends |
| `fix_homog_means` | with `do_subcloud_homog`: adds the level means straight to theta, pressure and vapour. The Fortran adds them to the full temperature, where single precision loses up to a fifth ([report 02](reports/02_morrison.md)) |
| `homog_vapour` | default 1; 0, with `do_subcloud_homog` only: the cooling by rain evaporation is spread over each level below cloud base, the vapour stays where the rain evaporated ([report 02](reports/02_morrison.md)) |
| `fix_calm_znt` | **on by default** (cm1-ucla `1915afa`): with `set_ust = 1`, the roughness is at most the height of the lowest level (report 04) |
| `fix_cloud_start` | **on by default** (cm1-ucla `f18f4d5`), `isnd = 16` or `snd_thl_qt = 1` only: the run starts with the cloud of the sounding; 0: with no cloud water ([report 14](reports/14_ss11.md)) |
| `lsnudge_zmin` | m: `do_lsnudge` acts only on levels centred above this height (CM1: everywhere). One file only; `do_lsnudge_u` and `_v` need `lspgrad = 0`, because CM1 then changes the geostrophic wind too |
| `sfc_z0h` | m, `sfcmodel = 3` only: roughness length for heat and moisture. 0 (default): that of the scheme, 5.5e-5 Re\*^-0.6 and at most 1e-4 m, about a tenth of 2e-4 m in moderate wind. ASTEX prescribes one length for wind, heat and moisture |
| `do_sfcflux_tv` (`&param23`) | sensible and latent heat flux in time from `sfcflux_tv.dat`, with `sfcmodel = 5` or 1 ([MAGPIE.md](MAGPIE.md), [report 20](reports/20_lba.md)) |
| `do_radheat_tv` | prescribed radiative heating: the tendency of temperature `dtdt` (K/s) of `radheat_tv.dat` (format of `lsforce_tv.dat`, columns `z dtdt`), linear in time, the same at all points of a level. `testcase` 0 or 20, `radopt = 0`. The profile of LBA: `scripts/deepening/radheat.py` ([report 20](reports/20_lba.md)) |
| `prcl_start`, `prcl_dxy`, `prcl_dz`, `prcl_z1`, `prcl_z2` | with `iprcl = 1`: parcels start at `prcl_start` (s), every `prcl_dxy` m from the domain's edge and every `prcl_dz` m from `prcl_z1` to `prcl_z2`. CM1 has this in `init3d.F`. Positions go to `parcels_<step>.bin` with every snapshot (layout in `driver/cm1k_parcels.cpp`); `prclfrq` must equal `tapfrq` |
| `do_sun_tv` | the sun is seen from the latitude and longitude of `sun_tv.dat` (title; `nt`; `t lat lon`; one line per time: s since the start, degrees north and east), linear in time, taken at the middle of the radiation interval; `ctrlat` and `ctrlon` are not used then. For cases that follow the air |
| `sfc_albedo`, `sfc_emiss` | of the sea, for the radiation; CM1 takes 0.08 and 0.98 from `LANDUSE.TBL` |
| `do_ps_tv` | the domain mean of the surface pressure follows `ps_tv.dat` (title; `nt`; `t ps`; one line per time: s, Pa) within about 10 minutes, through the dry mass that `apmasscon = 1` restores; theta and the hydrostatic balance do not change. Without it a column that the forcing warms gains pressure, because the lid keeps its mass: up to 9 hPa in 83 h of the flowers case. The air that leaves takes its vapour and energy with it: `cm1out_stats.nc` gets `dry_mass` and `psfc_mean` for budgets |
| `do_rad_tv` | pressure (Pa), temperature (K), vapour and ozone (kg/kg) for the radiation from `rad_tv.dat` (format of `lsforce_tv.dat`, columns `z p t qv o3`; one block is constant in time): all four above the model top instead of `input_sounding`, ozone at all heights instead of RRTMG's annual mean |
| `sfc_qsat_factor` | saturation specific humidity at the sea surface relative to fresh water (0.98 for salt water); 1 in CM1. Both surface schemes |
| `co2_ppm`, `ch4_ppm`, `n2o_ppm` | parts per million by volume for RRTMG; CM1 takes CO2 from the year (414 in 2020) and 1.774 and 0.319 for the others |
| `rad_rcemip_ozone` | 1: RRTMG takes the ozone of RCEMIP (Wing et al. 2018, their equation 1), a function of pressure alone, instead of the annual mean of CM1's table |
| `rad_no_cfc` | 1: no CCl4 and CFCs in the longwave (RCEMIP) |
| `sfc_min_wind` | m/s, `sfcmodel = 3` only: the wind that makes the fluxes, gusts included, is at least this (0.1 in CM1; 1 in RCEMIP) |
| `budgets` | budgets of theta, vapour, wind, water and energy in the output ([report 06](reports/06_io.md)). Changes no results |

`input_dir` (or `cm1k_run --input-dir DIR`): the directory of the input files of the case, if not that of the namelist ([MAGPIE.md](MAGPIE.md)).

`output_maps = 1` adds maps to the snapshots, for pictures and animations: cloud top and base (`ctop`, `cbase`: qc >= 1e-5 kg/kg, 0 without cloud), `th1` and `qv1`
at the lowest level, and the vertical velocity `w_z1` to `w_z3` at the w levels nearest to `map_z1` to `map_z3` (m; 0: none). With the 3-d switches off, a
snapshot of 2048 x 2048 columns is about 0.3 GB.

`output_qc = 1` puts cloud water into the snapshots without the other condensate that `output_q` brings.

`maps_frq` (s; 0: none) writes the 2-d fields of the snapshots alone, whether maps or CM1's own, to `cm1maps_NNNNNN.nc`, at the start and at the first step at
or after each multiple of `maps_frq`. So a run can keep maps every 5 minutes and 3-d fields every hour. Unlike `tapfrq` it does not shorten the adaptive time
step, so it changes no result; the file's `time` is the true time, up to a step late.

`hifrqfrq` (s; 0 or less, or longer than the run: none) writes `cm1out_hf_NNNNNN.nc` as CM1 does (`hifrq.F`, `io/cm1k_output_hf.cpp`), at the start and at each multiple: the
2-d fields that the `output_*` switches choose; horizontal slices at the levels nearest to the heights `hf_slab_z_<field>`; and vertical planes for the fields with
`hf_vslab_<field> = 1`, through the rows nearest to `hf_vslab_xz_y` and the columns nearest to `hf_vslab_yz_x`, up to `hf_vslab_ztop`. Fields: th, prs, u, v, w, qv, rh, qc, thv, thl, qt, qr, tke; not dbz.
**With `adapt_dt = 1` it shortens the step like `tapfrq`, so it changes the solution**, in CM1 too. Up to 24 Dec 2026 cm1k ignored it: to repeat an older run bit for bit, set it to 0.
Heights and coordinates are in m. Differences from CM1: the 2-d fields stay in the snapshots as well, the files are not compressed, and `output_hf_quantize` does nothing.
`output_coldpool = 1` adds `thv1` and `thv_int_cp` (integral of theta_v up to 0.8 times the height of the domain's cloud base, attribute `zref_cp`), `output_parcel` CIN and LCL (2: also CAPE and LFC).

`output_cn2` (0 to 2, default 0) computes the structure parameters of optical turbulence as `numdiss.F` of cm1-ucla does (`dynamics/cm1k_numdiss.hpp`): from the dissipation of kinetic energy and of
the variances and covariance of theta_l and total water by the sub-grid scheme, and by the advection scheme (its flux less the 6th-order one). 1: `cn2vis`, `cn2rf` in the snapshots; 2: `ct2`, `cq2`,
`ctq` too. With 1 or 2 the profiles hold domain means of the 11 dissipation rates and 10 parameters, and `hf_slab_z_ct2`, `hf_vslab_ct2` (also `cq2`, `ctq`) add slabs and planes to the hf files; these six
names are cm1k's own and CM1 stops on them. It needs `sgsmodel` 1 or 2 and 5th-order advection, takes 11 (with halos: 4 of them) 3-d arrays, works only in the steps that end at an output of the snapshots, profiles
or hf files, and changes no other result. The rates are those of the last Runge-Kutta stage: at t = 0 they are zero, and output written from a restart file without a step (`--write-now`) holds missing
values. Not in cm1k: `output_numdiss`.

## Adding a component

1. Derive from `Process`. `role()` is `"microphysics"`, `"sgs"`, `"surface"` or
   `"radiation"`; `Model` refuses to step if the namelist asks for a role that
   nobody fills.
2. Allocate own fields in `initialize(Model&)` and register those that are
   output, restarted or tested, and declare them in `restart_fields` ("Restart" below): `model.fields().add("kmh", kmh, Stagger::W)`.
   2-d (surface) fields are `FArray2`. Use the Fortran name; a name can be
   registered once.
3. If it calls `exp`, `log` or `pow`, use `libm::` (below).
4. Read options in `Config::from_namelist` (or an own struct built from the
   `Namelist`) and **throw** on every value that is not ported.
5. Put sources in their own directory, e.g. `src/cm1k/microphysics/`, and tests
   in `tests/microphysics/` with a `CMakeLists.txt`. Both are found by glob: no
   shared file needs editing.

Halo exchange: build the plan once, use it every step. One plan carries any
number of fields in one message per neighbour.

```cpp
HaloExchange h("km", decomp, {HaloField{kmh, Stagger::W, 1, kAll, 1, nk + 1}});
h.start();  /* ... work that does not need the halo ... */  h.end();
```

Global sums: use `ExactSum` (0 <= term < 128). The result does not depend on the
number of ranks, the loop order or the device. Plain `parallel_reduce` sums of
floating-point numbers do, and must not feed back on the solution.

## Kernel rules

- Loops: `Kokkos::parallel_for("name", box3(i1, i2, j1, j2, k1, k2), KOKKOS_LAMBDA(int i, int j, int k) {...})`
  with inclusive bounds; `box2` over columns with a serial k loop inside for
  vertical recurrences. Column work arrays belong in a per-column scratch
  struct or a preallocated field, not in a heap allocation inside the kernel.
- Copy members to locals before the lambda (`const auto tha = m_s.tha;`). nvcc
  does not allow device lambdas in private or protected member functions.
- Literals: write `0.5_r`. The suffix converts the decimal text directly to the
  working precision, as gfortran does; `0.5` makes the expression double.
- Keep the Fortran's operation order and parentheses, and its precision: a
  `double precision` local stays `double` in single-precision builds. `x**2` is
  `x*x`. `a**b` with real b is `pow_pos(a, b)` from `share/cm1k_math.hpp` if a is
  always positive. It and `libm::exp`, `libm::log`, `libm::pow` (`share/cm1k_libm.hpp`)
  give glibc's bits on GPUs too, in both precisions; `Kokkos::exp`, `log` and `pow` do
  not. Checked against glibc 2.38: single precision over all inputs of `exp` and `log`
  (2 and 0 differ), double over 1.3e10 random inputs of each, compiled for a CPU (none differs).
- FMA contraction is off on the host and the device. `CM1K_DEVICE_FMA` turns it
  on for CUDA; HIP builds always have it off. Measured on an A100: it would make the dynamics less than 1% faster.

## Initial state and driver

`initialize_case(model, InitConfig::from_namelist(nl, cfg))` (`src/cm1k/init/`)
fills the grid, base state, forcing and all "a" arrays, including the initial
`tkea`, then calls `Model::start`. `src/app/cm1k_run.cpp` is the time loop: a new
`Process` goes into `Model::add_default_processes` and needs no change there.

## Time step and output times

`model.time()` (`driver/cm1k_time_control.hpp`) holds the time step, the number of
acoustic steps and the clocks for output. It is a port of `getnewdt` and `dtsmall`.

- `adapt_dt = 0`: `dt = dtl` always.
- `adapt_dt = 1`: the step follows the Courant number (target 1; with `cfl_sum`, the default, also the sum over the directions) and the diffusion
  number, grows by at most 10 % per step, never passes `2 dtl`, and is cut so that a
  step ends on each output time.
- `time().due(TimeControl::Stat)` (also `Tape`, `Restart`, `Diag`, `Hifrq`) says whether that
  output is due after the step that has just ended. A new output must use it.
- A process must not keep `dt`: read `model.dt()` in every call.
- An interval of 0 or less means never. CM1 takes it as "every step" for `tapfrq`,
  `statfrq` and `diagfrq`.
- Restart files and cm1k's own dumps hold the clocks, so a restart gives the same
  bits. This differs from CM1's default `restart_reset_frqtim = .true.`, which starts
  the clocks again. A Fortran dump from a later step has no clock, so with
  `adapt_dt = 1` a run can only start from step 0 of it.

`cm1k_run --member N` (N > 0) gives other random perturbations, the same ones as the
Fortran with `oracle/cm1seed.patch` and `CM1_SEED_MEMBER=N`.

## Restart

`Model::write_restart(path)` and `load_restart(path)` (`src/cm1k/io/cm1k_restart.hpp`)
write and read one CDF-5 netCDF file. It holds the owned points of everything that
a step hands to the next, at working precision. A run continues with the same bits
on any number of ranks, on CPU or GPU. `cm1k_run` writes
`DIR/restart_NNNNNNNN.nc` every `rstfrq` seconds and at the end, and
`--restart-file F` continues from one.

A run holds a lock on `DIR/cm1k.lock` (`flock`) while it runs, and a second run into the same directory stops at its start. Two runs that wrote the same
profile file at once left records of each other in it ([issue 40](https://github.com/mahf708/cm1k/issues/40)). The lock goes away with the process, also if it is killed.

A process declares what it keeps in `restart_fields(RestartFields& r)`:

```cpp
void Rain::restart_fields(RestartFields& r) {
  r.carry("rain");                    // in the file; without a halo
  r.carry("ust", kAll);               // the one-layer halo is exchanged after reading
  r.derived("kmh");                   // recomputed in initialize() or before its next use
  r.scalar("next_call", &m_next);     // a double, the same on all ranks
}
```

- Every field that the process registers (1-d, 2-d or 3-d) must be named once.
  Otherwise `write_restart` throws, and `cm1k_run` stops at the start if `rstfrq > 0`.
  Memory that is not registered is not checked: register it.
- Register all fields in `initialize`, under the same conditions on all ranks.
- On a restart the model calls `initialize` first and then fills the carried fields.
  `model.restoring()` is true meanwhile; do not reset or advance them there.
- Processes are restored in the order they were added, so `initialize` may compute
  derived fields from the state and from earlier processes.

Reading throws if a checksum fails, if the grid, precision, `ptype`, `testcase` or
`cm1setup` differ, or if the file holds a field that the run does not use. Other
options may change; `cm1k_run` prints a warning for each. The file is written as
`<path>.tmp` and renamed when complete, so a killed run leaves no half file under
the final name. `--restart-files N` splits it into N files, `--background-io` writes while the
model runs on ([report 05](reports/05_restart.md)). Two restart files hold the same state if the `checksum` attributes
in `ncmpidump -h` are equal.

`Model::write_dump` and `load_dump` are for comparisons with the Fortran: one
directory per rank, readable only on the same decomposition (or from one rank).
They use the same declarations, but cannot hold scalars.

## Refinement

`cm1k_run namelist --refine F` starts a new run at t = 0 from restart file F of a coarser run of the same case (`init/cm1k_refine.hpp`). F may have several
parts, as for `--restart-file`. The domain is the same, dx and dy are a whole number of times smaller, and the levels are free below the coarse model top.
Each rank reads only the coarse columns under its own points, so no restart of the fine grid is ever written. The result does not depend on the decomposition.

- Interpolated, cubic in each direction (linear next to the lowest and highest level): wind on its own faces, theta, vapour and Exner function minus their base
  states, condensate, number concentrations and sub-grid TKE. All but the wind stay between the neighbouring coarse values. The TKE is multiplied by
  (fine width / coarse width)^(2/3). Condensate and number concentrations are then scaled, one factor for each species, to the volume mean of the coarse run
  (if both have the same top), because the limits add some around small clouds. Below the lowest coarse level the wind over the ground follows a logarithmic profile, and the rest is constant.
- New, as in any start: base state, forcing, surface fields, rain totals, microphysics tendencies of the last step, dry mass, clock and output times.
- Interpolated winds do not have the divergence of the coarse ones; the acoustic steps remove the difference. Nothing is projected and no noise is added.
- Refused: `ramp_sgs = 1` (the ramp would start again), forcing that depends on time, a moving sun, a base state with cloud, and another case, sounding, species or moving frame than in F.
- `tapfrq > 0` writes a snapshot at the start, as in any new run; `--no-first-snapshot` leaves that one out.

The log lists the volume mean and the largest value of each field before and after.

## Testing against the Fortran

`cm1k_validate` (in `tests/validation/`) reads `cm1dump` directories:
`stages N...` checks each part of a step from the Fortran's own input, `rad N...`
a radiation call from the state of step N, `turb
N...` only the surface layer and turbulence, `run N...` integrates from step 0
(`--from M`: from the dump of step M), `init` compares cm1k's own initial state (`--init`
starts `run` from it), `halos N...` compares halo points with a dump of the same
decomposition, `time N` measures speed, and `--tile X Y` repeats
a small case over a larger domain. `--tol 0` asks for equal bits; the default allows
round-off (2e-4 of a field's maximum in single precision, 2e-10 in double), so use `--tol 0`
to show that a change keeps the bits. The run fails if nothing was compared, and fields that the
dumps lack are listed.

The state checksum (`--checksum`, and in the validator) covers the prognostic fields of the
dynamics, on any number of ranks. It does not cover what the processes carry (accumulated rain, surface
and radiation fields). Those enter the state a step later, or not at all (rain). `cm1k_run --checksum`
therefore prints a second checksum at the end, over everything that a restart file holds.

The stage dumps come from an oracle build with `CM1_DUMP_STAGES`
(`W/dyncore/oracle`, branch `stage-dumps`): `step_N.s1` after solve1, `.s2` after
solve2, `.mp` after the microphysics. A microphysics port can test itself on
`.s2` (input) and `.mp` (output).
The cases are in `W/runs/stage_dump`, with `W = /pscratch/sd/m/mahf708/cm1port`.
