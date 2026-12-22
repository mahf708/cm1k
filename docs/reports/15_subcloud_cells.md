# BOMEX subcloud pattern against Koren et al. (2026) (22 Dec 2026)

Koren, Altaratz, Arieli and Moisa, "Sunglint imprints of steady subcloud cells anchoring intermittent trade cumulus", npj Clim. Atmos. Sci. 9, 159
([doi](https://doi.org/10.1038/s41612-026-01427-3)). Their SAM run of BOMEX has open cells about 1.5 km wide at 240 m that last for
hours, with the clouds rising from the cell walls.

**Verdict: the two models agree on how long the pattern lasts, under an hour, but not on its shape.** cm1k gives rolls along the wind; SAM's updrafts are only
slightly stretched. In both, updrafts at 1200 m gather over the updrafts at 240 m (SAM: over cloud water, below). Halving the surface friction velocity in cm1k gives SAM's shape, but not its low skewness; which stress SAM really had is not known.

**Corrected on 22 Dec, evening.** The first version compared with the printed figures only. It said that SAM's pattern has hardly any direction and lasts for hours.
The authors' own field says otherwise on both; see "The authors' SAM field".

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
| Paper, Fig. S1, read from the image (superseded by the archive, below) | 30% | 38% | 31% |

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

**Caution, 22 Dec: the comparisons with "SAM archive" in this report are not like with like.** The archive was made for the authors' 2025 paper
([doi](https://doi.org/10.1038/s41612-025-00924-1), same archive DOI), whose w is the mean over the lowest 400 m, not a slice at 240 m. cm1k's
numbers here are slices. The same mean is being computed from cm1k; until then, take the differences in variance, skewness, stretching and stress as open.

From the [archive of the paper](https://doi.org/10.34933/c2ff596a-eb3b-4f77-882d-b633ef971ce5), downloaded by Naser: w at one height and the liquid water path,
512 x 512 columns, 340 snapshots, drift removed by the authors. The files name no height, grid or interval; we take 50 m and 1 minute from the paper. The data are theirs and are not in this repository.

| | SAM archive | cm1k A | cm1k B |
|---|---|---|---|
| share of the variance of w by wavevector: within 30° of the wind, between, across | 22 to 24%, 33 to 37%, 40 to 44% | 12%, 24%, 64% | 14%, 25%, 62% |
| autocorrelation 0.5, along / across (m) | 134 to 145 / 90 to 95 | 242 / 117 | 166 / 93 |
| autocorrelation 0.2, along / across (m) | 203 to 218 / 173 to 189 | 544 / 173 | 528 / 151 |
| w variance (m²/s²), skewness, kurtosis | 0.12 to 0.13, 0.31 to 0.38, 2.8 | 0.17, 1.0, 4.0 | 0.19, 0.9, 3.9 |
| liquid water path (g/m²), if the file is in kg/m² | 7.8 to 8.9 | 8.06 | 9.07 |

- **The pattern does not last for hours in SAM, and cm1k's lasts about as long.** Correlation of w with an earlier snapshot, 250 m Gaussian, displacement left free, mean of four starts:

| Lag (min) | 5 | 10 | 20 | 30 | 45 | 60 | 90 | 120 |
|---|---|---|---|---|---|---|---|---|
| SAM | 0.96 | 0.89 | 0.74 | 0.62 | 0.47 | 0.34 | 0.19 | 0.10 |
| cm1k A | 0.93 | 0.82 | 0.67 | 0.55 | 0.43 | 0.32 | 0.19 | 0.13 |
| cm1k Afix | 0.94 | 0.85 | 0.72 | 0.62 | 0.49 | 0.40 | 0.27 | 0.19 |
| cm1k B, averaged to 50 m | 0.94 | 0.86 | 0.73 | 0.65 | 0.54 | 0.46 | 0.33 | 0.25 |

  Chance gives 0.11 to 0.12 in cm1k. The long stripes of the paper's Fig. 2b are in the data, but one stripe is not one cell.
- By the stricter measure of the table at the top (displacement of at most 300 m), SAM falls below 0.5 after 23 to 27 min and cm1k after 31 to 37.
- The wind direction is not in the file. We take the direction of the cloud trails in the paper's Fig. 2c.
- The variance and skewness are not those the paper gives for 240 m (0.21 and 0.42). The height may be another one, or the field was changed by the drift removal.
- There is no field at 1200 m, so Fig. 4c cannot be redone. The 100-minute means of w and liquid water path correlate at 0.24 to 0.29, like the 0.14 to 0.30 of w at two heights in cm1k.
- Measured by `scripts/subcloud/sam_archive.py`.

## What removes the rolls

One change at a time to run A: 50 m by 40 m, 12.8 km, 5 h, `umove = -8.2`, 3 members, hours 3 to 5. Job 6218235, 0.44 node-hours.

| | Control | `cnst_ust = 0.14` | SST 300 K, computed stress and fluxes | no WENO for velocity | WENO at every stage | SAM archive |
|---|---|---|---|---|---|---|
| variance share along / between / across (%) | 11 / 23 / 66 | **26 / 34 / 40** | 9 / 20 / 71 | 13 / 25 / 62 | 11 / 24 / 65 | 22 to 24 / 33 to 37 / 40 to 44 |
| autocorrelation 0.5, along / across (m) | 240 / 112 | **139 / 117** | 274 / 110 | 199 / 103 | 238 / 112 | about 140 / 92 |
| autocorrelation 0.2, along / across (m) | 574 / 167 | **246 / 187** | 683 / 161 | 510 / 156 | 554 / 167 | about 210 / 180 |
| w variance at 240 m (m²/s²) | 0.167 | 0.164 | 0.094 | 0.184 | 0.168 | 0.12 to 0.13 |
| w skewness at 240 m | 1.01 | 0.99 | 1.01 | 0.92 | 1.00 | 0.31 to 0.38 |
| u* (m/s) | 0.28 | 0.14 | 0.235 | 0.28 | 0.28 | not known |
| heat, vapour flux (W/m²) | 9.4, 145 | 9.4, 145 | 1.9, 101 | 9.4, 145 | 9.4, 145 | not known |
| -zi/L | 5.8 | 47 | 4.0 | 5.8 | 5.8 | |
| liquid water path (g/m²) | 8.38 | 7.59 | 5.03 | 6.91 | 8.23 | 7.8 to 8.9 |

- **The surface stress sets the stretching.** With half the friction velocity the pattern is stretched as little as SAM's, as expected when -zi/L goes from 6 to 47.
- This shows that a weaker stress is enough, not that SAM had one. BOMEX prescribes 0.28 m/s; 0.14 is a test, not a better BOMEX.
- Fluxes computed from a fixed SST of 300 K, which the paper's text could mean, make the rolls slightly stronger. The advection scheme changes little in the pattern.
- **The skewness stays unexplained**: about 1 in every cm1k run, about a third of that in SAM. So the stress is not the whole answer.
- Without WENO for velocity, liquid water falls by 1.5 g/m² (18%).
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

- Which surface stress the SAM run had. Its settings, u* or near-surface momentum flux would settle it; only the authors have them.
- Why w at 240 m is so much less skewed in SAM, and which height the archive's w is.
- Whether a fixed or a moving grid is closer to the converged answer. It needs one domain at 100, 50, 25 and 12.5 m in both frames; the runs here differ in domain and vertical grid too.
- Why cloud cover keeps rising with the speed of the grid.

Files: `F/subcloud` on Frontier (`F` in [LOCATIONS.md](../LOCATIONS.md)): `runs/{A,B,Afix,stock,why}`, `ana/`, `jobs/`.
