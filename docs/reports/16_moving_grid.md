# Why a moving grid gives more cloud water: the diffusion of the advection scheme (22 Dec 2026)

[Report 15](15_subcloud_cells.md) found 16 to 28% more liquid water in BOMEX when the grid moves with the cloud layer, in cm1k and in the
Fortran, and no effect of the time step. It left the kind of error open: "Error in space is then the main candidate, but it is not shown."
This report looks at the Fortran's fields and budgets for that error.

**Verdict: on a fixed grid the 5th-order advection scheme removes the short eddies along the wind; with the grid moving with the cloud
layer it does not.** Eddies 3 to 4 cells long keep 15% of their vertical-velocity variance along the wind, relative to across the wind,
on a fixed grid, and 88% on the moving grid. This is a diffusive error, which grows with the wind through the grid. It is not the
dispersive error of Lamaakel and Matheou, whose schemes are centred. The moving grid has the higher effective resolution. That this is
why it has more liquid water is likely, but not shown.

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

## Open

- **That the diffusion is the cause of the extra liquid water.** No run changed the diffusion alone, for example with a higher-order
  scheme on a fixed grid.
- **Which frame is closer to the converged answer.** In report 15 the fixed grid rises from 6.4 g/m² at 100 m to 7.5 g/m² at 25 m,
  towards the moving grid at 100 m (7.7 to 8.2 g/m²). That fits a moving grid that is less diffused, but the vertical grid changes too.
- **Why the gap does not shrink from 100 m to 25 m** (report 15). The scheme damps the last 6 cells at any grid spacing; whether the
  clouds depend on those cells at every spacing was not tested.
- **The sign for other models.** In SAM, BOMEX has fewer, larger clouds and more liquid water on a fixed grid (Wyant et al. 2018).
- **The surface layer in a moving frame.** BOMEX prescribes the friction velocity and the surface fluxes.
- Two members per speed, and four snapshots per run for the spectra.

## References

- Lamaakel and Matheou (2021), J. Comput. Phys. 427, 110012, [doi](https://doi.org/10.1016/j.jcp.2020.110012); [arXiv 1907.05554](https://arxiv.org/abs/1907.05554).
- Matheou, Chung, Nuijens, Stevens and Teixeira (2011), Mon. Wea. Rev. 139, 2918, [doi](https://doi.org/10.1175/2011MWR3599.1).
- Wyant, Bretherton and Blossey (2018), J. Adv. Model. Earth Syst. 10, 1537, [doi](https://doi.org/10.1002/2017MS001241).

Files: `scripts/subcloud/grid_speed.py` (table and first figure, from the run directories of the Fortran), `scripts/subcloud/advection_1d.py` (1-D test and second figure).
