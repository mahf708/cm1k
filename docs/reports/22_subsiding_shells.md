# 22. Why clear air sinks beside deep clouds: Mulhern et al. (2026) at 100 m (24 Dec 2026)

[Mulhern et al. (2026)](https://doi.org/10.5194/acp-26-13959-2026) ran CM1 with a wet-season and a dry-season sounding from the Amazon and
followed parcels down the thin sinking shells around the clouds. They ask what drives the shells, and why they are stronger in the dry
season. They have one run per season. This report repeats the pair with cm1k, six runs per season.

**Verdict: the main result for deep clouds holds, the sizes do not.** Their shells sink harder in the dry season mainly because of dynamic
pressure: 1.23 ± 0.33 of the 1.58 ± 0.48 m²/s² of extra work. The paper has 3.5 for that term, and more total work in the dry season; we do not know why yet.
The extra buoyancy of the dry season is offset by its own pressure in part (roughly half, 26 to 69%), where the paper says nearly entirely. Around congestus the difference is buoyancy, as they
say, but larger than theirs. **Not done yet:** the pair at 50 m, two more runs per season, and tests of the gap.

## Runs

- Setup from their archive ([30032242](https://doi.org/10.6084/m9.figshare.30032242)): 2000 x 2000 x 200 points at 100 m, 11 h, Morrison with ice, fixed
  surface fluxes, vapour nudged to the sounding with 6 h above 3.9 km, `psolver = 2`. `scripts/shells/make_case.py` writes the case.
- Their options were missing in cm1k and were added in [PR 53](https://github.com/mahf708/cm1k/pull/53): same bits as the Fortran, in single precision, on a dry case (1000 steps) and a stormy one
  with ice (1000 steps, adaptive), parcels included. The 100 m runs have no Fortran twin.
- The file of the nudging profile is not in the archive; the text says it is the first profile, and that is what we use.
- Frontier, 16 nodes, about 35 minutes per run to 10 h and 13 to 24 minutes for the last hour (jobs 6222911 to 6224764). The members differ in their random numbers only. `fix_clip_water = 0`, as in their Fortran.
- Hour 10 to 11: fields and 21.76 million parcels every 30 s, 120 times (36,030 to 39,600 s; the paper also has 36,000 s).
- `sample.py` splits the pressure as they do: a part due to buoyancy and one due to the wind (here, what is left of the model's pressure). *Effective buoyancy* is
  buoyancy plus its own pressure. `budget.py` picks parcels by their rules (500 m down, 1.5 m/s, 90% of the way in the shell) and integrates each force along the way down.
- *Deep* shells start at 5 km or higher, *congestus* shells between 2 and 5 km. Fig. 11 of the paper mixes them (1148 = 894 + 254 parcels dry, 749 = 489 + 260 wet),
  although its methods section says 5 km; Fig. 14 has them apart and is the one to compare with.

## What drives the shells

![Energy along the descent](img/22_shells_curves.png)

*Energy gained by the parcels on the way down. Lines: mean of six runs, bands: 95% range of that mean. Dashed: the paper's Fig. 14, traced from the page. Look at
(b): our two seasons differ about a third as much as theirs. In (c) they differ about half as much.*

At the time of the most kinetic energy, m²/s², 95% ranges over runs. The last column is the paper's single pair; the one before it is the scatter (one standard deviation) to
expect of a single pair, from our runs.

| Deep shells | Wet | Dry | Dry minus wet | Scatter of one pair | Paper, dry minus wet |
|---|---|---|---|---|---|
| Kinetic energy | 5.30 ± 0.32 | 6.51 ± 0.31 | 1.21 ± 0.39 | 0.42 | 2.3 |
| Buoyancy | 4.62 ± 0.33 | 5.32 ± 0.31 | 0.71 ± 0.39 | 0.43 | |
| Pressure due to buoyancy | -1.30 ± 0.28 | -1.67 ± 0.20 | -0.37 ± 0.30 | 0.32 | |
| Effective buoyancy | 3.32 ± 0.15 | 3.66 ± 0.19 | 0.34 ± 0.22 | 0.24 | -0.4 |
| Dynamic pressure (nonlinear) | 2.63 ± 0.25 | 3.85 ± 0.28 | 1.23 ± 0.33 | 0.36 | 3.5 |

The peak is picked from 21 points of the mean curve. It is flat for congestus, so the choice matters there: picked from 100 points the differences are 2.83 (buoyancy), 2.35 (effective buoyancy) and
-0.49 (dynamic); for deep shells nothing changes by more than 0.02.

| Congestus shells | Wet | Dry | Dry minus wet | Scatter of one pair | Paper, dry minus wet |
|---|---|---|---|---|---|
| Kinetic energy | 3.34 ± 0.10 | 4.11 ± 0.19 | 0.77 ± 0.19 | 0.20 | 0.5 |
| Buoyancy | 4.83 ± 0.13 | 7.91 ± 0.36 | 3.08 ± 0.36 | 0.36 | |
| Pressure due to buoyancy | -0.84 ± 0.06 | -1.34 ± 0.20 | -0.50 ± 0.20 | 0.20 | |
| Effective buoyancy | 4.00 ± 0.08 | 6.57 ± 0.21 | 2.57 ± 0.21 | 0.21 | 1.4 |
| Dynamic pressure (nonlinear) | 0.30 ± 0.09 | -0.25 ± 0.25 | -0.55 ± 0.25 | 0.26 | 0.6 |

![Dry minus wet](img/22_shells_difference.png)

*Dry minus wet at the time of the most kinetic energy. Circles: shells as the paper defines them (two grid cells). Squares: up to 200 m from cloud.*

- **Deep: dynamic pressure.** It is by far the largest difference, also in shells 200 m and 400 m wide (1.45 ± 0.40 and 1.10 ± 0.17; effective buoyancy 0.41 ± 0.23 and 0.30 ± 0.13).
- **The offset is partial and uncertain.** The pressure due to buoyancy takes back 0.37 of the extra 0.71 around deep clouds (26 to 69% when the runs are resampled). The paper's "nearly entirely" is about Fig. 11, all shells together;
  mixed in its proportions ours is 44%. In our runs the effective buoyancy is higher in the dry season at the peak; at the end of the descent we find no difference (-0.02 ± 0.27), where the paper has -1.7.
- **Congestus: buoyancy.** Its difference is larger than in the paper (2.57 or 2.35 against 1.4), and our dynamic term works against it (-0.55), where theirs is +0.6 and, they say, not significant.
- **The gap for deep shells has two parts.** Of the 2.3 between the dynamic terms at the peak, about 0.7 is how the work is split and 1.5 is work that the paper has in total and we do not. By the end of the descent the
  two forces together agree in the wet season (1.89 here, 1.86 in the paper) and not in the dry one (2.75 and 3.71).
- **Is it chance?** Against the scatter of single pairs like ours the dynamic term is six standard deviations away. That is too confident: the paper's parcel count (201 x 201 x 136) covers a quarter of the domain at their spacing. With a quarter
  of the clouds the scatter may double, which leaves about three standard deviations for the dynamic term, and makes the differences in effective buoyancy and kinetic energy possible by chance. An estimate, being tested.
- The forces add up to more than the kinetic energy (by 1.1 of 7.6 at the peak, dry deep shells; 2.4 at the end). The paper calls this the loss to the subgrid scheme and has a similar one (2.75 at the end of the dry deep shells). In our runs it is only what is left over: we did not compute the subgrid term.

## Why rising air makes its neighbours sink

![Air beside strong updrafts](img/22_shells_updraft.png)

This figure shows the mechanism in still pictures; it does not explain the size of the difference between the seasons (the updrafts are not matched in speed or height, and linear and nonlinear pressure are together).

*Mean over updrafts of 10 m/s or more between 4 and 12 km (first pair, four times each), by distance from the cloud edge (vertical line; cloud on the left) and height from the fastest
air. Dashed: the mean w is -0.5 m/s. Look right of the line in (c) and (g): the push is down above the fastest air and up below it.*

- **Low pressure at the rim of the updraft.** The strong change of w from the cloud to the clear air is a ring of rotating air around the updraft, and its low pressure sits near the height of the fastest air. It reaches out of the cloud,
  weaker (-4 Pa 100 m from the edge). Clear air a few hundred metres higher is pulled down towards it: -0.021 m/s² in the wet and -0.031 in the dry season, 300 m above, in the first cell outside.
- **Then it brakes them.** Below that height the push is upward. It is weaker but lasts longer: from the peak to the end of the descent the parcels lose most of the work again (2.63 to 0.14 wet, 3.85 to 1.03 dry).
- **Heavier air in the same thin layer.** The outermost cloudy cell and the first clear one are about twice as heavy for their surroundings in the dry season (buoyancy of the first clear cell at the height of the fastest air -0.016 against
  -0.008 m/s²). Evaporation into drier air is the likely reason; we did not separate cooling from vapour and condensate. The pressure of this layer takes back a third of its buoyancy in the dry season and a seventh in the wet one.
- **The sinking air** has a mean w of -1.7 m/s (dry) and -1.4 m/s (wet) 100 m from the edge, a little over half of it at 200 m, and -0.2 m/s in both seasons at 500 m. It is one or two cells wide; whether the grid sets that is a question for the 50 m runs.

## Differences from their analysis

| | Paper or archive | Here | Effect |
|---|---|---|---|
| Mean buoyancy of a level, moved to the pressure | text: all of it; notebook: the part due to temperature | all of it | moves work between buoyancy and its pressure only; deep, first pair: offset 43% at the peak in place of 35%; congestus: the pressure changes sign |
| Pressure forces at the parcels | the archived notebook exchanges y and z within the grid cell (`np.meshgrid` without `indexing="ij"`) | trilinear | at most 0.2 m²/s² at the peak and 0.5 at the end (first pair) |
| Interpolation | text: trilinear; notebook: radial basis functions | trilinear | not tested |
| Points along the descent | the last notebook drops points with w >= 0 and asks for 500 m of net descent | highest less lowest point | being tested |
| Shell mask | the code that makes it is not in the archive | cells next to cloud and their neighbours, after the text | not known |
| Linear dynamic term | factor 2 missing, and x and y mixed up, in the script | there | the term is about 0.2 or less |
| Release of the parcels | at the start of the run | at 10 h | being tested with the same storms |
| Runs per season | 1 | 6 | see above |

We cannot tell whether the published figures were made with the archived notebooks; in one place they were not (total kinetic energy). codex and agy read our scripts on 23 Dec and codex and a second reader this report on 24 Dec:
no error found in the pressure solver, the signs or the integral.

## Open

- **The size of the dynamic term**, 3.5 in the paper against 1.23 ± 0.33. Leads, each with a test queued on Frontier:
  - *Dry pressure forces taken 50 m too low.* The archived `ShellAnalysis.ipynb` computes the dry pressure forces twice under the same file names. The second version is on the middle of the layers, and `TrajectoryInterpolation.ipynb` reads it as if on
    their boundaries. There is no second version for the wet season. This would change the dry work alone, as seen. But in the saved notebook the second version has no
    execution number and the first one has, so it was not run in that session; it may never have been used.
  - *Mean pressure of a level.* Tested on one time of the first pair. The matrix of the archived solver is singular for the mean of a level, and its rounding error alone moves up to about 2 m²/s² between effective buoyancy and
    the dynamic term by the end of the descent, with either sign (400 draws per season with the base state changed by single-precision rounding). This could account for the different split in deep shells. It cannot change the sum of the two, so about
    1.5 of the 2.3 at the peak stays open, and it fits congestus poorly. The archived script stops at a typing error (`cfca`, read here as `cfa`), so it is not exactly what they ran.
  - *Other parcels*: released at the start of the run, in a quarter of the domain. They have 1.8 times as many deep parcels in the dry as in the wet season, we have as many in both.
- **50 m.** Both spin-ups are at 8 of 10 h on Frontier. Same physics, same analysis, shells of a fixed width in metres.
- Two soundings with slightly different winds and one microphysics scheme: this shows how these two soundings differ, not how the seasons do.
- Of the updrafts for the last figure 14 to 30% were left out because they are strongest at the edge of the range of heights searched, more in the dry season.
- Snapshots: only the first pair's are kept. Samples, parcels and restart files are kept for all runs (`F/shells/r100`). The first four of the other runs lost theirs before `check_samples.py` existed; their samples pass it.
