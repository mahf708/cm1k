# A trillion points on Frontier

20 December 2026. Code: branch `claude/tera`. Single precision. **1e12 points ran on 1,024 and on 4,096 nodes, with the same checksums.**

**Result so far: 1e12 points should fit on 1,024 nodes: their share per GCD ran on one node and used 52 of 64 GiB. What limits a tera-LES is the cost, not the memory.** With the changes below,
the GPU share of a 1e12-point run on 4,096 nodes takes 0.59 s per step in clear sky instead of 0.82 s, with the same bits.

## 1e12 points on 1,024 and 4,096 nodes

Job 6207213, 20 December 19:11 Eastern, 1 minute 29 s: 29240 x 29240 x 1170 = 1.0003e12 points on 8,192 GCDs (64 x 128 ranks, 457 x 228 x 1170 each), all physics,
clear sky, 20 steps of 0.342 s. **2.708 s/step, 3.69e11 point-steps/s.** One node with the same share per GCD takes 2.60 to 2.68 s/step, so weak scaling from 1 to
1,024 nodes is 96 to 99% efficient. The initial state took 11 s, one radiation call 10 s. Checksum after 20 steps `36d0f9c37267ac82`; node list in
`T/runs/tera1.6207213/nodelist.txt`. Binary: this branch before the merge with PR 38 (`T/bin/cm1k_run.s1`), which gives the same bits at that size.

Job 6208281 (debug QOS, 21 December 00:01 Eastern, 41 s) ran the same 20 steps on 4,096 nodes (32,768 GCDs, 128 x 256 ranks, 228 x 114 x 1170 each): **0.615 s/step,
1.63e12 point-steps/s**, with the same checksums at steps 0, 10 and 20 as on 1,024 nodes (other nodes, `T/runs/tera4.6208281/nodelist.txt`). The same share on 8 nodes
took 0.587 s, so weak scaling from 8 to 4,096 nodes is 95% efficient. From 1,024 to 4,096 nodes a step became 4.4 times faster: more than linear, since the smaller share
is faster per point. The initial state took 3 s and a radiation call 2.5 s.

| Nodes | GCDs | Points per GCD | s/step | Point-steps/s per node |
|---|---|---|---|---|
| 1 (share of 1,024) | 8 | 1.22e8 | 2.60 to 2.68 | 3.6e8 to 3.75e8 |
| 1,024 | 8,192 | 1.22e8 | 2.708 | 3.61e8 |
| 8 (share of 4,096) | 64 | 3.04e7 | 0.587 | 4.14e8 |
| 4,096 | 32,768 | 3.04e7 | 0.615 | 3.97e8 |

## The grid

200 x 200 km, 8 km deep, 6.84 m in all directions: 29240 x 29240 x 1170 = 1.0003e12 points, dt = 0.342 s. The alternative is 10 m and a box of 354 km
(35355 x 35355 x 800, dt = 0.5 s). The tests squeeze the 1170 levels into the 4 km of the RICO sounding (dz = 3.4 m), as report [10](10_scaling.md) does.

## Memory and cost, before the changes

From the one-node runs of report 10's thread (job 6206780): about 400 bytes per point and 6.6 GiB per GCD. So 1e12 points need at least 820 nodes; on 1,024 a GCD
uses about 52 of its 64 GiB. Measured later on one node with that share per GCD: 52.1 GiB (jobs 6207326, 6207469).

| Grid | Node-hours per simulated day, with clouds (factor 1.27), without radiation and files |
|---|---|
| 200 km, 6.84 m | 260,000 to 335,000 |
| 354 km, 10 m | 175,000 to 230,000 |

The range is that of the speed per node at 39 and 19 million points per GCD. A restart file would be about 113 TB and a snapshot about 100 TB (bytes per point of report 10).

## Changes

| Change | Why |
|---|---|
| `ExactSum` has a third integer | The sums of density and Exner function of the dry-mass correction overflow above 2^39 = 5.5e11 |
| Levels where a water species is zero on all ranks are skipped in advection, its limiter, the halo messages and (if all levels are) mixing | In shallow convection there is no ice, and cloud and rain fill a part of the levels. The result there was +0 anyway |
| The vertical solver reads a level from all arrays before it works on it, and two levels at once on the way down | The two sweeps were 45% of a step |
| `nodex` in the namelist group `&cm1k`, or `--set nodex=N` | Sets the number of ranks along x; 0 is CM1's choice |

## Speed

Clear sky, 40 steps, radiation not in the times, 64 GCDs on 8 nodes with 228 x 114 x 1170 points each (the share of 1e12 points on 4,096 nodes). Two runs each, within 1%:

| Version | s/step | Job |
|---|---|---|
| main (3d84ff7, with the new sum) | 0.820 | 6207009 |
| empty levels skipped, work during the acoustic messages | 0.690 | 6207009 |
| and the new vertical solver | 0.612 | 6207175 |
| without work during the acoustic messages | 0.597 | 6207175 |
| and two levels at once on the way down | **0.587** | 6207175 |

Cloudy RICO after 2 h, one GCD, 800 x 400 x 164, 60 steps: 1.427 s/step with main, 1.262 with skipped levels (job 6207141), 1.190 with the new solver (job 6207175).
All runs of one case have the same checksum.

**What did not help**

- Computing the inner points while the acoustic halo messages travel: 2 to 3% slower. The edges one point wide in i cost more than the wait. Going from 1 to 64 GCDs costs only 4% (main).
- More levels at once: three upwards is 7% slower, three or four downwards 0 to 1%. A first version that looped over an array of levels put it on the stack and took up to 2.6 times as long per step.
- Other rank layouts: subdomains of 456 x 57 are 1% faster than 228 x 114, 114 x 228 is 15% slower, 57 x 456 22%. Long in i is good for this GPU.

**The bigger share is slower per point.** The share of 1,024 nodes (8 GCDs on one node, 457 x 228 x 1170 each, 20 steps) takes 2.60 to 2.68 s/step (jobs 6207326, 6207212), or 3.64e8 to 3.75e8
point-steps/s per node, against 4.14e8 for the share of 4,096 nodes: 9 to 12% less. Why is not known. One radiation call takes 10.0 s there and 2.5 s on the smaller share.

## Cost with these changes

Clouds made a step 1.27 times as long on main. Clear steps became 1.40 times faster and cloudy ones 1.20 times, so the factor is now about 1.5. Without radiation and files:

| 200 km, 6.84 m, 1e12 points | 1,024 nodes | 4,096 nodes |
|---|---|---|
| Node-hours per simulated day, clear (measured step) | 195,000 | 177,000 |
| Same, RICO-like clouds (clear x 1.5, from one GCD) | 290,000 | 260,000 |
| Simulated hours per day of wall time, with clouds | 2.0 | 9.0 |

The clear steps are measured at full size; the cloud factor comes from one GCD. The same estimate with main (before PR 39) is 300,000 on 4,096 nodes. One simulated hour costs 10,000 to 12,000 node-hours. The 354 km
box at 10 m needs 32% fewer steps per day, so about 32% less.

## Next to earlier giga-LES

| | Points | Grid | Time step | Machine | Speed |
|---|---|---|---|---|---|
| Khairoutdinov et al. 2009 | 1.07e9 | 100 m, 205 km box, 256 levels | 2 s | 2,048 Blue Gene/L processors | 1 day in about six days |
| Bogenschutz et al. 2025 (DP-SCREAMv1), same case | about 1e9 | 100 m | | 512 Perlmutter GPU nodes | 12.6 days per day |
| This work | 1.0e12 | 6.84 m, 200 km box, 1170 levels | 0.34 s | 4,096 Frontier nodes | 0.56 days per day clear (20 steps measured), about 0.37 with clouds |

The cases differ (deep convection there, shallow here), so only size and throughput compare. A simulated day of tera-LES has about 5,500 times the point-steps of the 2009 run.

## Tests

After the merge with main up to PR 38 (budgets and new output): job 6207469 (5 nodes), with three checks repeated in 6207535 and 6207539 because Lustre was
slow during the first (statistics took 37 s instead of 0.2 s, one Fortran dump gave a short read, two radiation tests timed out). Everything passed:

- 36 of 36 unit tests in each precision, among them PR 38's twelve steps with all physics that must give fixed checksums. That test first failed with this branch: it puts cloud
  into the state between steps, so the levels to skip were out of date and mixing left the new cloud out. Main's own test passes on Frontier (job 6207468). Code that
  writes water between steps now calls `Dyncore::refresh_levels()` (docs/STATE.md); with it the checksums are the fixed ones.
- Against the Fortran, every bit. Single precision: stages of four cases (99, 354, 352, 354 fields) and two free runs (38 each). Double precision, against the Fortran with
  the exact dry-mass sum: stages of seven cases, initial states and free runs of four, and three restarted runs on 4 GCDs, one with RRTMG.
- RICO restarted from 4 ranks on 3 and on 8 (`nodex` 0, 2 and 8): the same files.

codex and agy reviewed the code; their valid points are fixed. A NaN in the wind no longer spreads to a skipped species, but still to temperature and vapour.
Not tested by hand: NVIDIA GPUs and CPUs.

## Where the runs are

`T = /lustre/orion/cli115/proj-shared/mahf708/cm1k/tera`: job scripts in `T/jobs` (copies in `scripts/tera`), result lines in `T/logs/<name>.<job>.log`, model logs in `T/runs`, reviews by codex and agy in `T/review`.
