# Test reports

| Report | Question | Answer |
|---|---|---|
| [00](00_fortran_ensembles.md) Fortran ensembles | How much does the Fortran differ from itself? | 48 BOMEX and 16 RICO runs; the stock random numbers are an outlier in BOMEX |
| [01](01_dynamics_core.md) Dynamics | Same bits as the Fortran? | yes in single precision |
| [02](02_morrison.md) Morrison microphysics | The same | yes, warm and ice; ice with Seifert-Beheng rain on synthetic columns only |
| [03](03_driver.md) Initial state, driver, many GPUs | Does a namelist run from its own start? | yes, with the Fortran's bits |
| [04](04_turbulence_surface.md) Turbulence, surface, moving grid | Same bits? | yes |
| [05](05_restart.md) Restart files | Same bits after a restart on other ranks? | yes |
| [06](06_io.md) netCDF output | CM1's files? | yes, apart from a list of variables; budgets by process are cm1k's own |
| [07](07_rrtmg.md) RRTMG radiation | Same bits? | yes; CM1 loses 7.2% of the sunlight under a low model top |
| [08](08_bomex_rico.md) Full BOMEX and RICO | Statistics like the Fortran's? | yes |
| [09](09_frontier.md) Frontier | AMD GPUs? | same bits in single precision |
| [10](10_scaling.md) Full-size runs | Does the 200 km domain run, and at what cost? | yes, to 4096 GPUs; 190 to 3,900 node-hours per simulated day |
| [11](11_a100_speed.md) Speed on A100 | How fast? | 1.3 to 1.7 times faster than the first version, same bits |
| [12](12_audit.md) Audit | What was wrong or unexplained? | the double-precision drift is explained and gone; several silent errors fixed |
| [13](13_tera.md) A trillion points | Does 1e12 points fit on Frontier, and at what cost? | yes: 20 steps ran on 1,024 and 4,096 nodes (0.615 s/step), same bits; about 260,000 node-hours per simulated day with clouds |
| [14](14_ss11.md) SS11 | Does the transition case run, with the Fortran's bits? | yes; 72 h on Maria's grid have the cloud cover of the six models of de Roode et al. (2016) |
| [15](15_subcloud_cells.md) Subcloud pattern | The steady cells of Koren et al. (2026)? | rolls along the wind, where SAM is only slightly stretched; SAM's w is also less skewed; neither lasts for hours; a moving grid gives 16 to 28% more cloud water, in the Fortran too |
| [16](16_moving_grid.md) Moving grid | Why does a moving grid give more cloud water? | on a fixed grid the 5th-order scheme diffuses the short eddies along the wind (Fortran budgets and spectra); at 9th order the fixed and the moving grid have the same liquid water, and it is the horizontal order that does it (two members) |
| [17](17_magpie.md) MAGPIE | Does the composite case run, with the Fortran's bits? | yes on a CPU, in both precisions, also with forcing that changes in time; with made-up inputs GPUs give the bits of the CPU |
| [18](18_gate_rce.md) GATE giga-LES and RCE | Do the two deep-convection cases of E3SM run as in their papers? | GATE at the paper's 100 m has its rain (12.4 against 12.2 mm/day) and latent heat flux, 10% less CAPE, and the first burst of rain an hour early; its forcing file already holds the radiative cooling, so the case runs without a radiation scheme. RCE at 300 K is within a few percent of CM1's published RCEMIP run |
| [19](19_dycoms.md) DYCOMS-II RF01, RF02 | Do the two stratocumulus cases run, with the Fortran's bits? | yes, on CPUs and GPUs; water path and entrainment of RF02 are within the observations, its surface rain is ten times too weak, mostly because its cloud is 60 m thinner than observed; RF01 entrains 40% too fast, mainly through sub-grid mixing at the inversion, partly through its 5 m levels |
| [20](20_lba.md) LBA | Does shallow-to-deep convection over land run, with the Fortran's bits? | yes, in both precisions, with storms; at 154 km and 100 m its deep clouds come up to an hour later than in Khairoutdinov and Randall (2006); cooling, nudging and drag do not explain it |
| [21](21_astex.md) ASTEX | Does the drizzling transition of the GASS/EUCLIPSE intercomparison run, and does it agree with its six LES? | mostly: inversion, entrainment, cover and latent heat are within or close to the spread of the six; 20% too much liquid water in the first night, which depends on the fall speed of drizzle |
| [22](22_subsiding_shells.md) Subsiding shells | Do the wet and dry runs of Mulhern et al. (2026) repeat, and what drives the shells? | dynamic pressure makes the deep shells of the dry season stronger, as they say, but by a third of their amount, which we cannot explain; the offset of the extra buoyancy is partial (8 runs per season at 100 m); three pairs at 50 m show no clear change around deep clouds, less buoyancy work around congestus, and narrower shells |
| [23](23_flowers.md) Flowers (EUREC4A, 2 Feb 2020) | Does cm1k make the flowers of Raghunathan et al. (2025)? | yes, up to 27 and 39 km wide in two members; the first cloud event is at the low end of their four LES with hardly any rain, the second is stronger than in most; moisture gathers in patches 5 h later than in MONC, cause not known: random numbers, a domain twice as wide, momentum advection with mixing length, and the large-scale forcing are not it |
| [25](25_magic.md) MAGIC Leg 15A | Does the transition along the ship's track run, and does it agree with the published LES (SAM)? | yes: the cloud breaks up at hour 60, as in SAM, and between 60 and 63 with finer cells, a larger domain, more droplets and other starts; all miss the first break-up that the ship saw at hour 39; the latent heat flux is 24 W/m2 too low, and at 17.5 m the first day has much less cloud than at 35 m |

Later reports correct earlier ones; a correction is marked with its date or a link in the earlier report.

## Format

One page per test, named `NN_<test>.md` (for example `08_bomex_rico.md`). Each page, following
"How Maria reads reports" in the port brief:

1. What was tested and how (runs, files, variables, time window).
2. The figure (C++ against the Fortran reference or ensemble), with a caption
   that says where to look.
3. The table of numbers, each with its origin (run, file, variable, window;
   measured, computed or estimated).
4. The verdict against the acceptance criterion, stated plainly, including
   failures and skipped parts.
5. Open problems. What stays open also gets an [issue](https://github.com/mahf708/cm1k/issues).
