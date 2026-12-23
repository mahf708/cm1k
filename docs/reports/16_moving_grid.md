# Why a moving grid gives more cloud water: the diffusion of the advection scheme (22 Dec 2026)

[Report 15](15_subcloud_cells.md) found 16 to 28% more liquid water in BOMEX when the grid moves with the cloud layer, in cm1k and in the
Fortran, and no effect of the time step. It left the kind of error open: "Error in space is then the main candidate, but it is not shown."
This report looks at the Fortran's fields and budgets for that error.

**Verdict: on a fixed grid the 5th-order advection scheme removes the short eddies along the wind; with the grid moving with the cloud
layer it does not, and this is why the two grids differ in liquid water.** Eddies 3 to 4 cells long keep 15% of their vertical-velocity
variance along the wind, relative to across the wind, on a fixed grid, and 88% on the moving grid. This is a diffusive error, which
grows with the wind through the grid. It is not the dispersive error of Lamaakel and Matheou, whose schemes are centred. With a
9th-order scheme, which damps eddies longer than 4 cells far less, the fixed and the moving grid have the same liquid water path
(7.27 g/m² each, two members), against 6.63 and 8.22 g/m² at 5th order. The horizontal order does this, not the vertical: with 9th
order in the horizontal alone the moving grid has 0.6 g/m² more than the fixed grid, with 9th order in the vertical alone 1.4 g/m²
more (standard deviation of one run 0.46 g/m²). The 9th-order value lies between the two 5th-order values; two members per case do
not say why.

## Runs

Fortran CM1 r21.0 with the UCLA changes (CM1_ASR_CPs `67e4093`), gfortran 13.3 `-O2`, single precision, one rank. Stock BOMEX namelist
(`les_ShallowCu`: 64 x 64 x 75, 100 m by 40 m, 6 h, 5th-order advection with WENO on the last Runge-Kutta stage), `imove = 1`,
`vmove = 0`, 3-D output every hour, diagnostics every 60 s. Four grid speeds, two members each (random numbers of
`oracle/cm1seed.patch`, members 1 and 2). The time step is 5.5 s on average in all runs. They ran on a cloud machine, about an hour
each; the outputs were not kept, the numbers of each run are in the table.

| `umove` (m/s) | 0 | -4.1 | -8.2 | -16.4 |
|---|---|---|---|---|
| wind through the grid, 500 to 2000 m (m/s) | -7.4 | -3.3 | +0.8 | +9.0 |
| liquid water path, hours 3 to 6 (g/m²), two members | 6.65, 6.61 | 7.43, 7.18 | 8.72, 7.73 | 6.91, 6.80 |
| cloud cover (%) | 9.7 | 10.0 | 10.2 | 10.5 |
| variance of w at wavelengths of 265 to 375 m, along the wind over across it | 0.15 | 0.26 | 0.88 | 0.09 |
| share of the scheme in the dissipation of resolved TKE, cloud layer (%) | 88 | 86 | 77 | 89 |

![BOMEX in the Fortran at four grid speeds](img/16_grid_speeds.png)

*Two members per grid speed, hours 3 to 6. (a) Liquid water path of each run against the wind through the grid. (b) Variance of w
along the wind over that across the wind, by wavelength, between 600 and 1600 m, from the 3-D fields at 3, 4, 5 and 6 h. (c) Liquid
water inside the clouds.*

- **Liquid water follows the wind through the grid, not the motion of the grid.** It is highest when the grid moves with the cloud layer
  (+24%, members +31% and +17%) and is back near the fixed-grid value when the grid moves at twice the wind (+3%). This agrees with
  the eight-member sweep of report 15.
- **The fixed grid has lost the short eddies along the wind.** Below a wavelength of about 600 m (6 cells) the three grids that do not
  follow the wind have less variance along the wind than across it, down to a tenth at 3 cells. The grid that follows the wind stays
  near 1. Total water behaves the same way (ratio 0.08 fixed, 0.83 moving).
- **The scheme does most of the dissipation in every frame.** CM1's budget of resolved TKE has two sinks: the diffusion implied by the
  advection scheme (`tkeb_res_idiff`) and the subgrid model (`tkeb_res_sgs`). In the cloud layer the scheme does 88% of the dissipation
  on a fixed grid and 77% on the moving one.
- Cloud cover rises with the grid speed and does not come back, as in report 15. Members differ by 0.4 to 0.7 points. The cause is not known.

## The scheme

The 5th-order flux is the centred 6th-order flux plus a diffusion term,

    -(|u| Δx⁵ / 60) ∂⁶φ/∂x⁶,

where u is the wind through the grid. A wave n cells long is damped at the rate (|u| / 60 Δx) (2 sin(π/n))⁶. Time for it to fall to
1/e on the stock grid (Δx = 100 m):

| Wavelength | 300 m (3 cells) | 400 m (4 cells) | 600 m (6 cells) | 800 m (8 cells) |
|---|---|---|---|---|
| fixed grid, 7.4 m/s | 30 s | 100 s | 14 min | 67 min |
| grid moving with the cloud layer, 0.8 m/s | 5 min | 16 min | 2 h | 10 h |

WENO on the last stage adds to this where the field is not smooth. The cells are 100 m wide and 40 m high and the vertical wind through
the grid does not change with the frame, so only the horizontal error does.

![Two kinds of advection error when air crosses the grid](img/16_advection_error.png)

*Three schemes, left to right: the leading error, a 1-D test, what the test shows, and what LES showed. The 1-D test is an illustration,
not model output: a Gaussian 300 m wide is carried for 20 minutes at the two grid-relative speeds of the BOMEX runs.*

- **Centred schemes disperse.** Short waves travel too slowly and their variance is kept. Lamaakel and Matheou (2021) ran RICO without
  rain at 40 m with centred 2nd-, 4th- and 6th-order schemes: the fixed grid had somewhat more turbulent energy and liquid water at
  2nd order, and the difference was gone at 6th order.
- **Odd-order schemes diffuse.** The variance is removed, in proportion to the wind through the grid. Closer to CM1 are the monotone
  schemes of Matheou et al. (2011, UCLA-LES, RICO: less numerical dissipation gives more cloud cover and liquid water, and a moving
  grid reduces the dissipation) and of Wyant et al. (2018, SAM).
- Both errors grow with the wind through the grid, so with either kind of scheme a run depends on `umove`.

## The same runs at 9th order

This test changes the scheme and nothing else: `hadvordrs = vadvordrs = hadvordrv = vadvordrv = 9` and `weno_order = 9`, on the fixed
grid and with `umove = -8.2`, two members each (added later on 22 Dec, same executable and machine). The 9th-order flux is the centred
10th-order flux plus the diffusion term -(|u| Δx⁹ / 1260) ∂¹⁰φ/∂x¹⁰, so a wave n cells long is damped at the rate
(|u| / 1260 Δx) (2 sin(π/n))¹⁰. On the fixed grid it falls to 1/e in 70 s at 3 cells, 9 min at 4 cells and 4.7 h at 6 cells (5th order:
30 s, 100 s, 14 min). The time step is 5.2 s on average on the fixed grid and 5.5 s on the moving one.

| | 5th order, fixed | 5th order, moving | 9th order, fixed | 9th order, moving |
|---|---|---|---|---|
| liquid water path, hours 3 to 6 (g/m²), two members | 6.65, 6.61 | 8.72, 7.73 | 7.31, 7.23 | 7.30, 7.24 |
| cloud cover (%) | 9.7 | 10.2 | 11.7 | 11.8 |
| variance of w at wavelengths of 265 to 375 m, along the wind over across it | 0.15 | 0.88 | 0.28 | 0.92 |
| share of the scheme in the dissipation of resolved TKE, cloud layer (%) | 88 | 77 | 80 | 67 |

![BOMEX in the Fortran at 5th and 9th order, fixed and moving grid](img/16_order9.png)

*Two members per case, hours 3 to 6. (a) Liquid water path of each run; the bar is the mean of the two. (b, c) Variance of w along the
wind over that across the wind, by wavelength, at 5th and at 9th order.*

- **At 9th order the frame does not matter.** Liquid water path is 7.27 g/m² on both grids; the two members of one grid differ by
  0.06 to 0.08 g/m². Cloud cover is 11.7 and 11.8%. At 5th order the moving grid has 24% more liquid water.
- **What the higher order gives back to the fixed grid is the band from 4 to 6 cells.** Along the wind over across it, the fixed grid
  has 0.28, 0.60 and 0.83 of the variance at 400, 530 and 640 m at 5th order, and 0.61, 1.16 and 1.00 at 9th order. Eddies of 3 cells
  are still lost at 9th order, and the liquid water is that of the moving grid all the same.
- **The 9th-order value is not the 5th-order value of the moving grid.** The fixed grid gains liquid water (6.63 to 7.27 g/m²) and the
  moving grid loses it (8.22 to 7.27 g/m²; its two 5th-order members are 1.0 g/m² apart). Cloud cover rises by 2 points on both. The
  higher order also changes the vertical advection and the WENO stage, in both frames. Less diffusion is therefore not simply more
  liquid water. The next section takes the two directions apart.

## Horizontal and vertical order apart

Stock CM1 cannot run this test. With WENO on, `wenocheck` in `param.F` sets the orders of both directions to `weno_order`
(`hadvordrs` and `vadvordrs` when `advwenos` is 1 or 2, `hadvordrv` and `vadvordrv` when `advwenov` is 1 or 2), and `adv.F` chooses
the WENO routine of both directions by `weno_order`.
`oracle/split_order.patch` is for this test only: `adv.F` uses the order of each direction, and two environment variables,
`CM1_HORDER` and `CM1_VORDER`, replace the orders after `wenocheck`. The runs take the 9th-order namelist, so that the halos are
wide enough, and set one of the two orders to 5. The rest is as above: fixed grid and `umove = -8.2`, members 1 and 2, same machine
(run on 22 and 23 Dec). Member 2 of the mixed cases ran on 4 ranks, the other runs on one.

Checks of the patched executable, in 10-minute runs, on the 602 variables of the diagnostics file:

- With neither variable set it gives the bits of the stock executable, at 5th and at 9th order.
- With the 9th-order namelist and both variables at 5 it gives the bits of the stock 5th-order run in the winds, the temperature,
  the water vapour, the liquid water path and the budgets. 24 variables differ: the flux partitions (`ufr`, `ufd` and the like), which
  `domaindiag.F` computes for `weno_order = 5` only.
- A 4-rank run gives the bits of the one-rank run of the same member (10 variables, the first 173 minutes).

| order, horizontal / vertical | 5 / 5 | 5 / 9 | 9 / 5 | 9 / 9 |
|---|---|---|---|---|
| liquid water path, fixed grid, hours 3 to 6 (g/m²), two members | 6.65, 6.61 | 7.46, 6.00 | 7.08, 7.29 | 7.31, 7.23 |
| liquid water path, moving grid (g/m²), two members | 8.72, 7.73 | 7.93, 8.30 | 7.86, 7.64 | 7.30, 7.24 |
| moving minus fixed, means of two members (g/m²) | +1.59 | +1.39 | +0.57 | 0.00 |
| cloud cover, fixed and moving (%) | 9.7, 10.2 | 9.8, 10.8 | 11.0, 11.2 | 11.7, 11.8 |
| variance of w at wavelengths of 265 to 375 m, along the wind over across it, fixed and moving | 0.15, 0.88 | 0.14, 0.90 | 0.27, 1.01 | 0.28, 0.92 |
| share of the scheme in the dissipation of resolved TKE, cloud layer, fixed and moving (%) | 88, 77 | 88, 76 | 81, 69 | 80, 67 |

![BOMEX in the Fortran by the order of the horizontal and of the vertical advection](img/16_split_order.png)

*Two members per case, hours 3 to 6; each point is one run, the bar is the mean of the two. H and V are the order of the horizontal
and of the vertical advection. (a) Liquid water path. (b) Cloud cover. (c) Variance of w along the wind over that across the wind, at
wavelengths of 265 to 375 m.*

- **The frame matters when the horizontal order is 5, whatever the vertical order.** The moving grid has 1.59 and 1.39 g/m² more
  liquid water than the fixed grid with the horizontal order at 5, and 0.57 and 0.00 g/m² more with it at 9. Over both vertical
  orders that is 1.49 against 0.28 g/m², each ± 0.32.
- **The vertical order changes the liquid water by less than the noise.** From 5 to 9 in the vertical, over both horizontal orders:
  +0.09 g/m² on the fixed grid and -0.29 g/m² on the moving grid, each ± 0.32. The short eddies along the wind and the share of the
  scheme in the dissipation follow the horizontal order too (0.15 and 0.14 against 0.27 and 0.28; 88% against 80 to 81%, fixed grid).
- **Cloud cover follows the horizontal order more than the vertical.** Over both grids it rises by 1.3 points from 5 to 9 in the
  horizontal and by 0.5 points from 5 to 9 in the vertical, each ± 0.17.
- **Two members are few.** The two members of the 5 / 9 case on the fixed grid have 7.46 and 6.00 g/m². From the eight pairs of
  members, the standard deviation of one run is 0.46 g/m². A difference between two cases of the table then has a standard error of
  0.46 g/m², and a difference between two means of four runs 0.32 g/m². The members of the 9 / 9 cases are 0.06 to 0.08 g/m² apart;
  whether those runs vary less than the others was not tested.
- **Whether the moving grid loses liquid water at the higher order is not settled.** From 5 / 5 to 9 / 9 it goes from 8.22 to
  7.27 g/m², twice the standard error. The loss comes with the horizontal order (-0.66 g/m² over both vertical orders) more than
  with the vertical order (-0.29 g/m²), each ± 0.32.

## Open

- **Whether the moving grid has less liquid water at 9th order than at 5th, and why.** The horizontal diffusion was already small
  there. With two members the loss is twice its standard error, and the mixed-order runs put it on the horizontal order no more
  firmly than that. It needs more members per case; report 15 used 8.
- **Which frame is closer to the converged answer.** In report 15 the fixed grid rises from 6.4 g/m² at 100 m to 7.5 g/m² at 25 m,
  towards the moving grid at 100 m (7.7 to 8.2 g/m²). That fits a moving grid that is less diffused, but the vertical grid changes too.
  In the Fortran at 100 m, the 9th-order scheme gives 7.3 g/m² in both frames.
- **Why the gap does not shrink from 100 m to 25 m** (report 15). The scheme damps the last 6 cells at any grid spacing; whether the
  clouds depend on those cells at every spacing was not tested.
- **The sign for other models.** In SAM, BOMEX has fewer, larger clouds and more liquid water on a fixed grid (Wyant et al. 2018).
- **The surface layer in a moving frame.** BOMEX prescribes the friction velocity and the surface fluxes.
- Two members per case (standard deviation of one run 0.46 g/m² of liquid water path), and four snapshots per run for the spectra.
- `oracle/split_order.patch` is a test hook, not a proposal for CM1: whether `adv.F` should take the order of each direction when
  WENO is on is a question for the Fortran.

## References

- Lamaakel and Matheou (2021), J. Comput. Phys. 427, 110012, [doi](https://doi.org/10.1016/j.jcp.2020.110012); [arXiv 1907.05554](https://arxiv.org/abs/1907.05554).
- Matheou, Chung, Nuijens, Stevens and Teixeira (2011), Mon. Wea. Rev. 139, 2918, [doi](https://doi.org/10.1175/2011MWR3599.1).
- Wyant, Bretherton and Blossey (2018), J. Adv. Model. Earth Syst. 10, 1537, [doi](https://doi.org/10.1002/2017MS001241).

Files: `scripts/subcloud/grid_speed.py` (table and first figure, from the run directories of the Fortran), `scripts/subcloud/advection_1d.py` (1-D test and second figure), `scripts/subcloud/advection_order.py` (5th against 9th order and the mixed orders: tables, third and fourth figure), `oracle/split_order.patch` (the two orders apart, test only).
