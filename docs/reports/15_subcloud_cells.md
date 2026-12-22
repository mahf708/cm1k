# BOMEX subcloud pattern against Koren et al. (2026) (22 Dec 2026)

Koren, Altaratz, Arieli and Moisa, "Sunglint imprints of steady subcloud cells anchoring intermittent trade cumulus", npj Clim. Atmos. Sci. 9, 159
([doi](https://doi.org/10.1038/s41612-026-01427-3)). Their SAM run of BOMEX has open cells about 1.5 km wide at 240 m that last for
hours, with the clouds rising from the cell walls.

**Verdict: the two models agree on how long the subcloud pattern lasts, under an hour, but not on its shape or statistics.** Measured in the same way,
cm1k's updrafts are rolls along the wind and SAM's are only slightly stretched; SAM's w has 1.5 times the variance and a third of the skewness. A weaker surface stress in cm1k gives
SAM's stretching, but neither its variance nor its skewness. In cm1k the updrafts at 1200 m gather, weakly, over those at 240 m.

**Corrected twice on 22 Dec.** The first version used the printed figures only and said that SAM's pattern lasts for hours and has hardly any direction; the authors' field says otherwise.
The second compared that field with cm1k at 240 m, but it is a mean over the lowest 400 m. Now both are that mean. The conclusions on shape, skewness and lifetime held;
the variance changed sides, from cm1k above to cm1k below.

## Runs

cm1k `448d608`, single precision, Frontier. Stock BOMEX namelist (`les_ShallowCu`), 25.6 km square, 8 h, w at both heights every 60 s,
`imove = 1`, `umove = -8.2`, `vmove = 0`. Windows of 100 minutes from hour 3 to 8, as long as the paper's.

| Run | Grid | Job, node-hours |
|---|---|---|
| A | 50 m by 40 m, 512 x 512 x 75. Grid spacing of the paper; its domain is 4 km high, not 3 | 6217211, 0.28 |
| B | 25 m, 1024 x 1024 x 120. The lower map is at 250 m, there is no level at 240 | 6217212, 2.66 |
| Afix | A with a fixed grid (`imove = 0`) | 6217451, 0.25 |
| stock | stock grid, 4 members, each with a fixed and a moving grid | 6217442, 0.05 |

## Numbers

Range over the three windows. Measured by `scripts/subcloud/koren2026.py`, which defines every quantity.

| | A | B | Paper (SAM, 50 m) |
|---|---|---|---|
| w at 240 m: variance (m²/s²) | 0.166 to 0.170 | 0.190 to 0.197 | 0.21 |
| skewness | 0.98 to 1.00 | 0.92 to 0.98 | 0.42 |
| kurtosis | 4.0 to 4.1 | 3.8 to 4.0 | 2.95 |
| w at 1200 m: variance | 0.111 to 0.112 | 0.116 to 0.118 | 0.14 |
| skewness | 3.2 to 3.9 | 2.9 to 3.2 | 2.90 |
| kurtosis | 42 to 51 | 35 to 39 | 37.91 |
| wavelength where the mean amplitude of w240 peaks (km) | 1.7 to 2.1 | 1.7 to 2.0 | about 1.3 (their Fig. S1, read by us) |
| correlation of w240 at the start with the 100-min mean of w1200, peak | 0.05 to 0.14 | 0.07 to 0.15 | not given |
| the same, mean w240 | 0.14 to 0.26 | 0.16 to 0.30 | not given |
| noise of these correlations (one standard deviation) | 0.009 to 0.018 | 0.008 to 0.019 | |
| w240 correlation with its start below 0.5 after (min) | 9 | 7 | |
| the same, smoothed with a 250 m Gaussian | 31 to 37 | 35 to 37 | "hours" (from a time-space plot) |
| w1200, smoothed | 3 | 3 | |

- The cloud layer agrees with the paper in skewness and kurtosis. The subcloud layer does not: twice the skewness.
- The peak of the coupling lies 0.2 to 0.55 km from zero displacement for the window means, downwind and to +y. The paper has it at zero.
- The peak of 1 in the paper's Fig. 4c cannot be a plain correlation of a snapshot with a 100-minute mean. We think it is scaled to its
  largest value. The paper does not say, so only the position and the sign change can be compared.

## Rolls, not cells

Share of the amplitude-squared of w240 by direction of the wavevector (33% each if there is no preferred direction). Rolls along x show as a large last column.

| | within 30° of x (the wind) | 30 to 60° | within 30° of y |
|---|---|---|---|
| A | 11 to 12% | 23 to 25% | 63 to 65% |
| Afix | 7 to 9% | 21 to 24% | 67 to 72% |
| B | 14 to 15% | 24 to 26% | 60 to 63% |
| Paper, Fig. S1, read from the image (the archive, below, is better) | 30% | 38% | 31% |

Distance at which the autocorrelation of w240 falls to 0.5 and 0.2, along and across the wind:

| | 0.5, along / across (m) | 0.2, along / across (m) |
|---|---|---|
| A, hour 5.5 | 242 / 117 | 544 / 173 |
| Afix, hour 5.5 | 292 / 122 | 665 / 181 |
| B averaged to 50 m, hour 5.5 | 179 / 97 | 546 / 156 |
| Paper, Fig. 5d | 126 / 80 | 194 / 143 |

The paper's rows were measured from the images in the article. Fig. S1 is cut at about 0.45 km, does not say which axis is the wind, and 2%
of its pixels near the ring are saturated; Fig. 5d is resampled to 56 m per pixel. The archive, below, is the better source.

- The rolls are there at hour 1, at both grid spacings, and with a fixed grid. Dropping the first 2 h, as the paper does, would not remove them.
- They are plausible for this case. The stress and fluxes are prescribed (u* = 0.28 m/s, virtual temperature flux 0.0176 K m/s), so
  L = -96 m and -zi/L is about 6 with zi = 560 to 600 m. Rolls give way to cells gradually, with most of the change up to -zi/L of about 15 to 20
  ([Salesky et al. 2017](https://doi.org/10.1007/s10546-016-0220-3)).
- That SAM is so much less stretched at the same nominal forcing is the open question. The paper mentions a fixed SST of 300 K; computed fluxes do not
  explain it (tests below).

## The authors' SAM field

From the [archive](https://doi.org/10.34933/c2ff596a-eb3b-4f77-882d-b633ef971ce5), downloaded by Naser: w and the liquid water path, 512 x 512 columns, 340 snapshots, drift removed by the authors.
The files have no labels. The archive was made for the authors' 2025 paper ([doi](https://doi.org/10.1038/s41612-025-00924-1), same archive), which says: 50 m and 40 m grid, every minute,
hours 2 to 8, and w averaged over the lowest 400 m. The data are theirs and are not in this repository.

cm1k was rerun with w on all levels every minute and averaged over the lowest 10 levels (0 to 400 m). The maps of the reruns are identical to the first ones. Hours 3 to 5:

| Mean of w over 0 to 400 m | SAM archive | cm1k A | cm1k Afix | cm1k A, slice at 240 m |
|---|---|---|---|---|
| variance (m²/s²) | 0.122 to 0.130 | 0.085 | 0.093 | 0.166 |
| skewness | 0.31 to 0.38 | 1.04 | 1.07 | 1.00 |
| kurtosis | 2.8 to 2.9 | 4.2 | 4.2 | 4.0 |
| variance share along / between / across the wind (%) | 22 to 24 / 33 to 37 / 40 to 44 | 11 / 23 / 66 | 7 / 20 / 73 | 11 / 24 / 65 |
| autocorrelation 0.5, along / across (m) | 134 to 145 / 90 to 95 | 260 / 116 | 319 / 121 | 236 / 112 |
| autocorrelation 0.2, along / across (m) | 203 to 218 / 173 to 189 | 563 / 171 | 695 / 179 | 537 / 166 |
| liquid water path (g/m²), if the file is in kg/m² | 7.8 to 8.9 | 8.2 | 6.5 | 8.2 |

- **The averaging does not explain the difference.** It halves cm1k's variance and leaves the skewness and the stretching as they are. The plain mean of the 11 faces gives the same picture (variance 0.077).
- No level of cm1k below 1600 m has a skewness below 0.6; between 40 and 600 m it is 0.9 to 1.2. So no other height or depth in the subcloud layer explains it either.
- The archive fits the sunglint paper's text: 0.21 m²/s² at 240 m there and 0.13 for the layer mean is a ratio like cm1k's 0.17 and 0.09. SAM's skewness is low in both.
- The wind direction is not in the file. We take the direction of the cloud trails in the sunglint paper's Fig. 2c.
- There is no field at 1200 m, so Fig. 4c cannot be redone. The 100-minute means of w and liquid water path correlate at 0.24 to 0.29.

**The pattern does not last for hours in either model.** Correlation of w (0 to 400 m) with an earlier snapshot, 250 m Gaussian, displacement left free, mean of four starts; chance gives about 0.11:

| Lag (min) | 5 | 10 | 20 | 30 | 45 | 60 | 90 | 120 |
|---|---|---|---|---|---|---|---|---|
| SAM archive | 0.96 | 0.89 | 0.74 | 0.62 | 0.47 | 0.34 | 0.19 | 0.10 |
| cm1k A | 0.93 | 0.83 | 0.68 | 0.56 | 0.43 | 0.32 | 0.20 | 0.13 |
| cm1k Afix | 0.94 | 0.86 | 0.73 | 0.63 | 0.50 | 0.41 | 0.27 | 0.20 |

- The 240 m slice of cm1k gives the same within 0.01. The long stripes of the papers' space-time plots are in the data, but one stripe is not one cell.
- Repeating the authors' drift removal (whole-column shifts from minute to minute) on cm1k changes none of these numbers. It would if maps were compared at a fixed place: the
  errors of the shifts add up, and the correlation after 30 min drops from 0.56 to 0.14.

SAM numbers from `scripts/subcloud/sam_archive.py`; cm1k from `ana/layer.py` and `ana/drift.py` on Frontier. Jobs 6218599 to 6218601, 0.92 node-hours.

## What removes the rolls

One change at a time to run A: 12.8 km, 5 h, `umove = -8.2`, hours 3 to 5, mean of w over 0 to 400 m, 3 members.

| | u* (m/s) | -zi/L | variance share along / between / across (%) | autocorrelation 0.5, along / across (m) | variance (m²/s²) | skewness | liquid water path (g/m²) |
|---|---|---|---|---|---|---|---|
| SST 300 K, computed stress and fluxes | 0.235 | 4.0 | 8 / 19 / 73 | 306 / 113 | 0.046 | 1.08 | 5.0 |
| control | 0.28 | 5.8 | 10 / 22 / 67 | 265 / 116 | 0.085 | 1.05 | 8.4 |
| `cnst_ust = 0.24` | 0.24 | 9.2 | 15 / 27 / 58 | 214 / 116 | 0.083 | 1.04 | 7.9 |
| `cnst_ust = 0.20` | 0.20 | 16 | 20 / 30 / 50 | 177 / 119 | 0.083 | 1.02 | 7.5 |
| `cnst_ust = 0.14` | 0.14 | 47 | 26 / 34 / 40 | 146 / 123 | 0.089 | 0.99 | 7.6 |
| SAM archive | not known | | 22 to 24 / 33 to 37 / 40 to 44 | 134 to 145 / 90 to 95 | 0.122 to 0.130 | 0.31 to 0.38 | 7.8 to 8.9 |

- **The rolls give way gradually as the stress falls**, and SAM's shares lie between those at 0.20 and 0.14 m/s. BOMEX prescribes 0.28; the others are tests, not a better BOMEX.
- **The stress is not the whole answer.** Variance and skewness hardly respond to it, and SAM's updrafts are also narrower across the wind than in any run here. That a weaker stress is enough for the
  stretching does not show that SAM had one.
- Fluxes computed from a fixed SST of 300 K, which the sunglint paper's text could mean, make the rolls slightly stronger. The 2025 paper says the run was started from surface fluxes.
- The advection scheme changes little in the pattern (slices at 240 m, job 6218235): without WENO for velocity the shares are 13 / 25 / 62 and the skewness 0.92, with WENO at every stage as in the
  control. Without WENO for velocity, liquid water falls by 1.5 g/m² (18%).
- Not tested: less mean wind, which is fixed in the code.

## The cell radius is no test

The paper gets a mean cell radius of 0.99 km (0.86 and 0.93 km in two sunglint scenes) from a watershed of a filtered field, and
does not describe the filter. In cm1k the same measure gives 0.34 to 0.38 km with 100 m of smoothing and 1.01 to 1.07 km with 400 m. A random field with the same spectrum
gives the same radii within 8%. So a radius near 1 km can be had from cm1k's rolls too, and says nothing about cells.

## A moving grid gives more cloud water, in the Fortran too

Not looked for, but it matters for the production run, which moves its grid. Hours 3 to 6; mean ± standard deviation of the members.
Fixed is `imove = 0`; moving is `umove = -8.2` m/s, the mean wind of the cloud layer.

| Grid | Runs per frame | Liquid water path, fixed to moving (g/m²) | Rise | Cloud cover, fixed to moving (%) |
|---|---|---|---|---|
| stock (100 m), Fortran `78c10fc`, single | 4 | 6.72 ± 0.68 to 7.87 ± 0.18 | 17% | 9.2 to 10.3 |
| stock, cm1k, single | 8 | 6.40 ± 0.34 to 8.21 ± 0.64 | 28% | 9.6 to 10.2 |
| stock, cm1k, double | 8 | 6.64 ± 0.41 to 7.73 ± 0.35 | 16% | 9.5 to 10.5 |
| 50 m, 25.6 km (Afix, A) | 1 | 6.36 to 8.06 | 27% | 10.9 to 12.8 |
| 25 m, 12.8 km | 2 | 7.53 to 9.07 | 20% | 15.6 to 17.8 |

**It is the Fortran's behaviour, not an error of the port.** With the same switches and random numbers, all 8 cm1k runs follow their
Fortran partners for 6 h (statistics within 5e-7, profiles within 1e-4, apart from the resolved TKE of report 06).

**It behaves like an error of the grid-relative wind.** Eight cm1k members per speed on the stock grid (double precision with `imove = 1` in every row):

| `umove` (m/s) | 0 | -4.1 | -8.2 | -12.3 | -16.4 |
|---|---|---|---|---|---|
| liquid water path, single (g/m²) | 6.40 | 7.22 | 8.21 | 7.05 | 6.64 |
| liquid water path, double | 6.64 | 7.26 | 7.73 | 7.31 | 6.58 |
| cloud cover, single (%) | 9.6 | 9.9 | 10.2 | 10.4 | 10.4 |

- Liquid water is highest when the grid moves with the clouds and falls equally on both sides. `umove = 0` equals `imove = 0`.
- Cloud cover does not fall again beyond -8.2; the cause is not known. We read the Coriolis, geostrophic wind and surface stress terms in both
  codes: all use the wind over the ground. BOMEX without perturbations, so without eddies, is the same in all frames in double precision (6e-7 m/s).
- Results that depend on the speed of the grid are known: [Lamaakel and Matheou (2019)](https://arxiv.org/abs/1907.05554) trace them to dispersion errors
  of the advection scheme. The scheme here is 5th order. The gap does not clearly shrink from 100 m to 25 m; the time step was scaled with the grid.
- The time step does not explain it (next table). Error in space is then the main candidate, but it is not shown: the gap does not shrink with the grid.
- Which frame is closer to the converged answer is not known. That the moving one has the smaller grid-relative wind makes it the better guess, no more.
- In single precision without eddies the mean wind differs between frames by up to 0.045 m/s after 6 h. In double precision it does not.

Shorter time steps, hours 3 to 6, mean ± standard deviation of the members (stock grid in double precision with a fixed step; 25 m with the adaptive step at its cap):

| Grid, members per frame | Step (s) | Liquid water path fixed, moving (g/m²) | Difference ± standard error |
|---|---|---|---|
| stock, 8 | 3 | 6.97 ± 0.33, 8.11 ± 0.32 | 1.14 ± 0.16 |
| stock, 8 | 1.5 | 6.97 ± 0.38, 8.00 ± 0.47 | 1.03 ± 0.21 |
| stock, 8 | 0.75 | 7.00 ± 0.53, 8.10 ± 0.32 | 1.10 ± 0.22 |
| 25 m, 2 | 1.5 | 7.53 ± 0.26, 9.07 ± 0.38 | 1.54 ± 0.33 |
| 25 m, 2 | 0.75 | 7.81 ± 0.09, 9.32 ± 0.26 | 1.50 ± 0.19 |

Neither frame changes measurably with the step on the stock grid. A change of the gap by up to 0.6 g/m² would have gone unseen. The acoustic step stayed about the same and is not tested.

So: move the grid with the cloud layer, state `umove` with every cloud cover and liquid water path, and compare runs only at the same `umove`.
Report 08 used a fixed grid.

Jobs 6217602 to 6217605, 6217863, 6217864, 6217900, 6217901, 6218047, 6218050, 6218052 (6.3 node-hours). Files: `F/subcloud/runs/frames`, `F/subcloud/ana/frames.py`.

## Open

- Why SAM's w is so much less skewed and has more variance. Its surface stress, advection scheme, subgrid model and any filtering of w would help; only the authors have them.
- Whether a fixed or a moving grid is closer to the converged answer. It needs one domain at 100, 50, 25 and 12.5 m in both frames; the runs here differ in domain and vertical grid too.
- Why cloud cover keeps rising with the speed of the grid.

Files: `F/subcloud` on Frontier (`F` in [LOCATIONS.md](../LOCATIONS.md)): `runs/{A,B,Afix,stock,why,layer}`, `ana/`, `jobs/`.
