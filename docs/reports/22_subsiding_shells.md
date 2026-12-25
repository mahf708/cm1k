# 22. Why clear air sinks beside deep clouds: Mulhern et al. (2026) at 100 m (24 Dec 2026)

[Mulhern et al. (2026)](https://doi.org/10.5194/acp-26-13959-2026) ran CM1 with a wet-season and a dry-season sounding from the Amazon and
followed parcels down the thin sinking shells around the clouds. They ask what drives the shells, and why they are stronger in the dry
season. They have one run per season. This report repeats the pair with cm1k, eight runs per season.

**Verdict: the main result for deep clouds holds, the size does not.** Shells around deep clouds sink harder in the dry season mainly because of dynamic
pressure: 1.18 ± 0.23 of the 1.50 ± 0.35 m²/s² of extra work. A few clouds with many parcels carry much of it: with every cloud counted once it leads by little (0.66 against 0.48 for effective buoyancy).
The paper has 3.5 for that term. A sample as small as theirs scatters about twice as much as ours, which makes their kinetic energy and effective buoyancy compatible with ours, but not this term; rounding in the archived
pressure solver could add to it. The extra buoyancy of the dry season is offset by its own pressure in part (58%, range 35 to 78%), where the paper says nearly entirely. Around congestus the difference is buoyancy, as they say.
**Preliminary at 50 m** (one pair, 24 of 60 minutes): dynamic pressure still makes the difference around deep clouds, by an amount within the scatter at 100 m; around congestus effective buoyancy does clearly less work.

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

*Dry minus wet at the time of the most kinetic energy. Circles: shells as the paper defines them (two grid cells). Squares: up to 200 m from cloud.*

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
- **The sinking air** has a mean w of -1.7 m/s (dry) and -1.4 m/s (wet) 100 m from the edge, a little over half of it at 200 m, and -0.2 m/s in both seasons at 500 m. It is one or two cells wide; whether the grid sets that is a question for the 50 m runs.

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

## 50 m, first 24 minutes (preliminary)

Same physics and analysis, times 36030 to 37440 s in both. One pair at 50 m against the eight runs per season at 100 m; "scatter" is that of one 100 m pair in the same 24 minutes. A single pair further than about
2.4 scatters from the mean is outside the 95% range. Shells are 200 or 400 m wide: the paper's two cells would be half as wide at 50 m. The first 12 minutes alone are in the last column to show how much so short a window moves.

| Dry minus wet, m²/s² | 100 m (scatter) | 50 m | Distance in scatters | 50 m, first 12 min |
|---|---|---|---|---|
| Deep, 200 m: dynamic, peak | 1.53 (0.68) | 1.10 | -0.6 | 0.43 |
| Deep, 200 m: dynamic, end | 1.03 (0.45) | 0.98 | -0.1 | -0.03 |
| Deep, 200 m: effective buoyancy, peak | 0.30 (0.39) | -0.36 | -1.6 | 0.04 |
| Deep, 200 m: kinetic energy, peak | 1.15 (0.78) | 0.33 | -1.0 | 0.36 |
| Deep, 400 m: dynamic, peak | 0.97 (0.45) | 0.65 | -0.7 | 0.15 |
| Deep, 400 m: dynamic, end | 0.72 (0.41) | 0.72 | 0.0 | 0.11 |
| Deep, 400 m: effective buoyancy, peak | 0.31 (0.21) | 0.01 | -1.4 | 0.28 |
| Congestus, 200 m: effective buoyancy, peak | 1.84 (0.43) | 1.02 | -1.8 | 0.87 |
| Congestus, 200 m: effective buoyancy, end | 3.19 (0.38) | 2.15 | -2.6 | 1.99 |
| Congestus, 200 m: dynamic, peak | -0.53 (0.37) | -0.24 | 0.7 | -0.49 |
| Congestus, 400 m: effective buoyancy, peak | 0.94 (0.09) | 0.63 | -3.4 | 0.57 |
| Congestus, 400 m: effective buoyancy, end | 1.52 (0.15) | 1.00 | -3.3 | 0.92 |

- **Deep shells: as at 100 m so far.** The difference between the seasons is in the dynamic term and not in effective buoyancy. The difference in kinetic energy is smaller, within the scatter. One pair would miss a moderate change.
- **Congestus: less work by effective buoyancy in both seasons**, 3.43 against 4.95 (wet) and 5.58 against 8.14 (dry) at the end in 200 m shells, 7 to 9 times the scatter of one run. Buoyancy still makes the difference between the
  seasons, about a third less of it.

## Open

- **50 m.** The other 36 minutes of the hour are being computed. More pairs at 50 m may be needed for the deep shells.
- Two soundings with slightly different winds and one microphysics scheme: this shows how these two soundings differ, not how the seasons do.
- Of the updrafts for the last figure 14 to 30% were left out because they are strongest at the edge of the range of heights searched, more in the dry season.
- Snapshots: only the first pair's are kept. Samples, parcels and restart files are kept for all runs (`F/shells/r100`). The first four of the other runs lost theirs before `check_samples.py` existed; their samples pass everything in it that needs no snapshots.
