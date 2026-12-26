# 22. Why clear air sinks beside deep clouds: Mulhern et al. (2026) at 100 m (24 Dec 2026)

[Mulhern et al. (2026)](https://doi.org/10.5194/acp-26-13959-2026) ran CM1 with a wet-season and a dry-season sounding from the Amazon and
followed parcels down the thin sinking shells around the clouds. They ask what drives the shells, and why they are stronger in the dry
season. They have one run per season. This report repeats the pair with cm1k, eight runs per season.

**Verdict: the main result for deep clouds holds, the size does not.** Shells around deep clouds sink harder in the dry season mainly because of dynamic
pressure: 1.18 ± 0.23 of the 1.50 ± 0.35 m²/s² of extra work. A few clouds with many parcels carry much of it: with every cloud counted once it leads by little (0.66 against 0.48 for effective buoyancy).
The paper has 3.5 for that term. A sample as small as theirs scatters about twice as much as ours, which makes their kinetic energy and effective buoyancy compatible with ours, but not this term; rounding in the archived
pressure solver could add to it. The extra buoyancy of the dry season is offset by its own pressure in part (58%, range 35 to 78%), where the paper says nearly entirely. Around congestus the difference is buoyancy, as they say.
**At 50 m** (three pairs) dynamic pressure is still the largest difference around deep clouds (1.0, range 0.2 to 1.8, in shells 200 m wide), and we find no change in the difference between the seasons there, though one as large as the extra buoyancy itself could hide in the scatter. Around congestus effective buoyancy does clearly less work, and so does its difference.

## Runs

- Setup from their archive ([30032242](https://doi.org/10.6084/m9.figshare.30032242)): 2000 x 2000 x 200 points at 100 m, 11 h, Morrison with ice, fixed
  surface fluxes, vapour nudged to the sounding with 6 h above 3.9 km, `psolver = 2`. `scripts/shells/make_case.py` writes the case.
- Their options were missing in cm1k and were added in [PR 53](https://github.com/mahf708/cm1k/pull/53): same bits as the Fortran, in single precision, on a dry case (1000 steps) and a stormy one
  with ice (1000 steps, adaptive), parcels included. The 100 m runs have no Fortran twin.
- The file of the nudging profile is not in the archive; the text says it is the first profile, and that is what we use.
- Frontier, 16 nodes, about 35 minutes per run to 10 h and 13 to 24 minutes for the last hour (jobs 6222911 to 6226374). The members differ in their random numbers only. `fix_clip_water = 0`, as in their Fortran.
- Hour 10 to 11: fields and 21.76 million parcels every 30 s, 120 times (36,030 to 39,600 s; the paper also has 36,000 s).
- `sample.py` splits the pressure as they do: a part due to buoyancy and one due to the wind (here, what is left of the model's pressure). *Effective buoyancy* is
  buoyancy plus its own pressure. `budget.py` picks parcels by their rules (500 m down, 1.5 m/s, 90% of the way in the shell) and integrates each force along the way down.
- *Deep* shells start at 5 km or higher, *congestus* shells between 2 and 5 km. Fig. 11 of the paper mixes them (1148 = 894 + 254 parcels dry, 749 = 489 + 260 wet),
  although its methods section says 5 km; Fig. 14 has them apart and is the one to compare with.

## What drives the shells

![Energy along the descent](img/22_shells_curves.png)

*Energy gained by the parcels on the way down. Lines: mean of eight runs, bands: 95% range of that mean. Dashed: the paper's Fig. 14, traced from the page. Look at
(b): our two seasons differ about a third as much as theirs, and in (c) about half as much.*

At the time of the most kinetic energy, m²/s², 95% ranges over runs. The last column is the paper's single pair; the one before it is the scatter (one standard deviation) to
expect of a single pair, from our runs.

| Deep shells | Wet | Dry | Dry minus wet | Scatter of one pair | Paper, dry minus wet |
|---|---|---|---|---|---|
| Kinetic energy | 5.35 ± 0.24 | 6.46 ± 0.22 | 1.11 ± 0.29 | 0.39 | 2.3 |
| Buoyancy | 4.67 ± 0.26 | 5.38 ± 0.24 | 0.70 ± 0.32 | 0.42 | |
| Pressure due to buoyancy | -1.33 ± 0.20 | -1.74 ± 0.24 | -0.41 ± 0.29 | 0.38 | |
| Effective buoyancy | 3.34 ± 0.11 | 3.63 ± 0.16 | 0.29 ± 0.18 | 0.24 | -0.4 |
| Dynamic pressure (nonlinear) | 2.65 ± 0.17 | 3.83 ± 0.19 | 1.18 ± 0.23 | 0.31 | 3.5 |

| Congestus shells | Wet | Dry | Dry minus wet | Scatter of one pair | Paper, dry minus wet |
|---|---|---|---|---|---|
| Kinetic energy | 3.33 ± 0.08 | 4.07 ± 0.15 | 0.74 ± 0.16 | 0.20 | 0.5 |
| Buoyancy | 4.94 ± 0.12 | 7.67 ± 0.25 | 2.73 ± 0.26 | 0.33 | |
| Pressure due to buoyancy | -0.87 ± 0.06 | -1.32 ± 0.13 | -0.45 ± 0.14 | 0.18 | |
| Effective buoyancy | 4.06 ± 0.10 | 6.34 ± 0.16 | 2.28 ± 0.18 | 0.23 | 1.4 |
| Dynamic pressure (nonlinear) | 0.27 ± 0.07 | -0.17 ± 0.20 | -0.44 ± 0.20 | 0.25 | 0.6 |

![Dry minus wet](img/22_shells_difference.png)

*Dry minus wet at the time of the most kinetic energy. Circles: shells as the paper defines them (two grid cells). Squares: up to 200 m from cloud.
Bars: 95% range over the runs, eight per season at 100 m and three at 50 m.*

- **Deep: dynamic pressure.** It is by far the largest difference, also in shells 200 m and 400 m wide (1.36 ± 0.30 and 1.03 ± 0.15; effective buoyancy 0.37 ± 0.19 and 0.28 ± 0.11).
- **Large clouds carry it.** Counted by cloud and not by parcel (members 0 to 5) the dynamic term is 0.66 and effective buoyancy 0.48 at the peak; by the end buoyancy leads (0.60 against 0.19). Leaving out the largest cloud changes little, so it is several clouds.
- **The offset is partial and uncertain.** The pressure due to buoyancy takes back 0.41 of the extra 0.70 around deep clouds (35 to 78% when the runs are resampled). The paper's "nearly entirely" is about Fig. 11, all shells together;
  mixed in its proportions ours is 47%. At the end of the descent we find no difference in effective buoyancy (-0.11 ± 0.33), where the paper has -1.7.
- **Congestus: buoyancy.** Its difference is larger than in the paper (2.28 against 1.4), and our dynamic term works against it (-0.44), where theirs is +0.6 and, they say, not significant.
- The forces add up to more than the kinetic energy (by 1.1 of 7.5 at the peak, dry deep shells; 2.4 at the end). The paper calls this the loss to the subgrid scheme and has a similar one (2.75 at the end of the dry deep shells). In our runs it is only what is left over: we did not compute the subgrid term.

## Why rising air makes its neighbours sink

![Air beside strong updrafts](img/22_shells_updraft.png)

This figure shows the mechanism in still pictures; it does not explain the size of the difference between the seasons (the updrafts are not matched in speed or height, and linear and nonlinear pressure are together).

*Mean over updrafts of 10 m/s or more between 4 and 12 km (first pair, four times each), by distance from the cloud edge (vertical line; cloud on the left) and height from the fastest
air. Dashed: the mean w is -0.5 m/s. Look right of the line in (c) and (g): the push is down above the fastest air and up below it.*

- **Low pressure at the rim of the updraft.** The strong change of w from the cloud to the clear air is a ring of rotating air around the updraft, and its low pressure sits near the height of the fastest air. It reaches out of the cloud,
  weaker (-4 Pa 100 m from the edge). Clear air a few hundred metres higher is pulled down towards it: -0.021 m/s² in the wet and -0.031 in the dry season, 300 m above, in the first cell outside.
- **Then it brakes them.** Below that height the push is upward. It is weaker but lasts longer: from the peak to the end of the descent the parcels lose most of the work again (2.65 to 0.13 wet, 3.83 to 1.05 dry).
- **Heavier air in the same thin layer.** The outermost cloudy cell and the first clear one are about twice as heavy for their surroundings in the dry season (buoyancy of the first clear cell at the height of the fastest air -0.016 against
  -0.008 m/s²). Evaporation into drier air is the likely reason; we did not separate cooling from vapour and condensate. The pressure of this layer takes back a third of its buoyancy in the dry season and a seventh in the wet one.
- **The sinking air** has a mean w of -1.7 m/s (dry) and -1.4 m/s (wet) 100 m from the edge, a little over half of it at 200 m, and -0.2 m/s in both seasons at 500 m. It is one or two cells wide, and the grid has a part in that (see 50 m).

## Differences from their analysis

| | Paper or archive | Here | Effect |
|---|---|---|---|
| Mean buoyancy of a level, moved to the pressure | text: all of it; notebook: the part due to temperature | all of it | moves work between buoyancy and its pressure only; deep, first pair: offset 43% at the peak in place of 35%; congestus: the pressure changes sign |
| Pressure forces at the parcels | the archived notebook exchanges y and z within the grid cell (`np.meshgrid` without `indexing="ij"`) | trilinear | at most 0.2 m²/s² at the peak and 0.5 at the end (first pair) |
| Interpolation | text: trilinear; notebook: radial basis functions | trilinear | not tested |
| Points along the descent | the last notebook drops points with w >= 0 and asks for 500 m of net descent | highest less lowest point | at most 0.1 |
| Shell mask | the code that makes it is not in the archive | cells next to cloud and their neighbours, after the text | not known |
| Linear dynamic term | factor 2 missing, and x and y mixed up, in the script | there | the term is about 0.2 or less |
| Release of the parcels | at the start of the run | at 10 h | at most 0.3 in the deep shells at the peak and the end, same storms |
| Runs per season | 1 | 8 | see above |

We cannot tell whether the published figures were made with the archived notebooks; in one place they were not (total kinetic energy). codex and agy read our scripts on 23 Dec and codex and a second reader this report on 24 Dec:
no error found in the pressure solver, the signs or the integral.

## Why is the paper's dynamic term larger?

3.5 in the paper against 1.18 ± 0.23 at the peak. About 0.7 of the gap is how the work is split between effective buoyancy and the dynamic term, 1.6 is work that the paper has in total and we do not. The tests use members 0 to 5,
or the first pair where the pressure is needed again (Frontier job 6226639; output in `F/shells/review`).

| Tried | Result |
|---|---|
| A sample as small as theirs | Their parcel count (201 x 201 x 136) covers a quarter of the domain at their spacing. Pairs of random quarters of our runs give 1.1 with a 95% range of -0.4 to 2.4 for the dynamic term; 3.5 or further out comes up in 0.05% of them. Kinetic energy (-1.1 to 2.9) and effective buoyancy (-1.1 to 1.4) include the paper's 2.3 and -0.4. |
| The archived solver | Its matrix is singular for the mean of a level. Rounding alone (base state changed by single-precision rounding, 400 draws, all 120 times) moves -0.8 to 1.1 (wet) and -0.6 to 0.6 (dry) between effective buoyancy and the dynamic term at the peak, about twice that at the end, usually with one sign for the whole hour. It cannot change their sum. |
| Both together | reach 3.5 in about 3% of cases (rough: taken as independent) |
| Dry pressure forces 50 m off | The archived `ShellAnalysis.ipynb` has a second dry version of the forces on the middle of the layers, read later as if on their boundaries; it has no execution number, so it may never have been used. Changes the difference by -0.1. |
| y and z exchanged, their stricter choice of points, largest cloud left out | at most 0.1 each at the peak |
| Parcels released at the start of the run, as in the paper | First pair, the same storms bit for bit: dynamic term 1.36 at the peak (1.40 with the release at 10 h) and 1.10 at the end (0.93). Not the reason for their larger number of dry than wet deep parcels either: 2392 dry and 3387 wet. |
| Forces and positions at different times | 30 s would change the budget by several m²/s², in both seasons the same way; the paper is higher in the dry and lower in the wet season. No sign of it in the archive. |

So the gap is not explained. A rare draw together with the numerical error could make it; nothing else we tried does. Left to test: their radial basis interpolation, and the profile
of the nudging, which we had to guess. The archived solver stops at a typing error (`cfca`, read here as `cfa`), so it is not exactly what they ran.

## 50 m

Same physics, same analysis, the same hour (36030 to 39600 s): three pairs at 50 m against the eight runs per season at 100 m. Shells are 200 or 400 m wide, because the paper's two cells are half as wide at 50 m. Ranges are 95% (Welch).
In the first pair the dry season had less buoyancy work than the wet one around deep clouds. The other two pairs were run to test that, with the first three rows fixed as the question before they started. `scripts/shells/grids.py` gives this table to within 0.05
(the kinetic energy is flat at its peak, and rounding in the file of curves can move the peak by a point).

| Dry minus wet, m²/s² | 100 m | 50 m | 50 m less 100 m | The three pairs |
|---|---|---|---|---|
| **Deep, 200 m: buoyancy, peak** | 0.82 (0.52 to 1.12) | 0.34 (-0.50 to 1.18) | -0.48 (-1.30 to 0.34) | -0.51, 0.72, 0.81 |
| **Deep, 200 m: effective buoyancy, peak** | 0.35 (0.15 to 0.55) | 0.06 (-0.43 to 0.56) | -0.29 (-0.74 to 0.16) | -0.26, 0.15, 0.30 |
| **Deep, 200 m: dynamic, peak** | 1.36 (1.05 to 1.66) | 1.01 (0.19 to 1.83) | -0.34 (-1.03 to 0.35) | 1.24, 0.56, 1.23 |
| Deep, 200 m: dynamic, end | 0.99 (0.76 to 1.22) | 0.53 (-0.33 to 1.39) | -0.46 (-1.17 to 0.25) | 0.88, 0.31, 0.40 |
| Deep, 200 m: kinetic energy, peak | 1.14 (0.81 to 1.47) | 0.90 (0.17 to 1.63) | -0.24 (-0.89 to 0.41) | 0.92, 0.66, 1.11 |
| Deep, 400 m: effective buoyancy, peak | 0.28 (0.17 to 0.39) | 0.16 (-0.33 to 0.65) | -0.12 (-0.58 to 0.35) | -0.08, 0.30, 0.26 |
| Deep, 400 m: dynamic, peak | 1.03 (0.88 to 1.18) | 0.88 (0.68 to 1.08) | -0.15 (-0.37 to 0.07) | 1.06, 0.72, 0.86 |
| Congestus, 200 m: effective buoyancy, peak | 1.99 (1.72 to 2.26) | 1.31 (0.77 to 1.85) | -0.68 (-1.13 to -0.23) | 1.21, 1.14, 1.58 |
| Congestus, 200 m: effective buoyancy, end | 3.24 (2.98 to 3.50) | 2.42 (1.75 to 3.09) | -0.82 (-1.35 to -0.29) | 2.37, 2.15, 2.75 |
| Congestus, 200 m: dynamic, peak | -0.53 (-0.77 to -0.30) | -0.43 (-0.96 to 0.10) | 0.10 (-0.31 to 0.51) | -0.38, -0.26, -0.66 |
| Congestus, 400 m: effective buoyancy, peak | 0.96 (0.88 to 1.03) | 0.68 (0.54 to 0.82) | -0.28 (-0.39 to -0.16) | 0.66, 0.63, 0.75 |

- **Deep: the loss of buoyancy did not repeat.** The two new pairs have 0.72 and 0.81, like the runs at 100 m; the first pair was one draw from the edge. The dynamic term is the only one of the three that is clearly above zero at 50 m, and the largest on average,
  but buoyancy is larger in the second pair. None of the differences between the grids is clear of zero. That is not proof that the grids agree: the ranges are about as wide as the signal.
- **Deep, within each season, the forces do less work at 50 m**: at the peak in 200 m shells effective buoyancy 3.31 against 3.78 (wet) and 3.37 against 4.13 (dry), the dynamic term 2.53 against 2.84 and 3.54 against 4.20. Clear of zero for effective buoyancy in the dry season and the
  dynamic term in the wet one.
- **The paper's 3.5 is not reached at 50 m either**: 1.01 (0.19 to 1.83) in 200 m shells and 1.02 (0.20 to 1.83) in two-cell shells, which are only 100 m wide there.
- **Congestus: effective buoyancy does less work in both seasons**, 3.34 against 4.97 (wet) and 5.76 against 8.21 (dry) at the end in 200 m shells. It still makes the difference between the seasons, 25 to 34% less of it. This is the clearest effect of the grid.
- **The forces add up better.** Around deep clouds (200 m) they exceed the kinetic energy at the end by 0.8 (wet) and 1.2 (dry), against 1.9 and 2.9 at 100 m. So a good part of that excess at 100 m belongs to the grid and the sampling, or to subgrid stress that shrinks with the spacing; we cannot tell which.
- **The shell itself is not resolved.** Beside strong updrafts (first pair, 68 wet and 67 dry, at 37800 s) the fastest sinking is in the first clear cell at either spacing, -1.5 m/s at 50 m from the edge against -1.5 (wet) and -1.8 (dry) at 100 m, and it falls to half within
  200 m in place of 300 m. 200 m from the edge the two grids are closer: -0.7 against -0.8 (wet) and -1.0 (dry).
- Short windows mislead: in the first pair the dynamic term differed by 0.43 over the first 12 minutes, 1.10 over the first 24 and 1.24 over the hour.

## Open

- **Three pairs at 50 m** leave a range of ±0.8 for the change of the deep buoyancy difference; with the same scatter eight pairs would leave ±0.5, the size of the change itself. A finer grid would show whether the shells keep narrowing.
- Two soundings with slightly different winds and one microphysics scheme: this shows how these two soundings differ, not how the seasons do.
- Of the updrafts for the last figure 14 to 30% were left out because they are strongest at the edge of the range of heights searched, more in the dry season.
- Snapshots: only the first pair's are kept. Samples, parcels and restart files are kept for all runs (`F/shells/r100`). The first four of the other runs lost theirs before `check_samples.py` existed; their samples pass everything in it that needs no snapshots.
