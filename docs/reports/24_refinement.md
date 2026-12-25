# Starting a fine run from a coarse one

25 December 2026. Code: `--refine` ([STATE.md](../STATE.md#refinement)). Single precision, Frontier.

**Result: a run started from the restart file of a coarser one begins without a pressure pulse or spikes, and its smallest eddies are there after about 5 minutes.
Cloud water overshoots after the start: by 13% at 10 minutes in the 164 km run at 20 m, where it was back down by 30 minutes. At 5 m a step in real clouds costs 1.145 s with 3.3e7 points per GPU,
which makes about 15,000 node-hours per simulated hour for 1.07e12 points on 4,096 nodes (extrapolated from 64 nodes).**

## Runs

| | Coarse run | Fine run | Nodes | Job |
|---|---|---|---|---|
| A | RICO, 20.5 km, 20 m, 24 h, 70 droplets per cm3 | 2048 x 2048 x 400 at 10 m, 600 s | 8 | 6229054 (932fcb5) |
| B | the same | 4096 x 4096 x 1000 at 5 m (4 m in the vertical), 10 min | 64 | 6229105 (443bb1a) |
| C | RICO, 164 km, 40 m, 24 h, 35 droplets per cm3 | 8192 x 8192 x 200 at 20 m, 1 h | 64 | 6229147 (443bb1a) |

All with Seifert-Beheng rain, `cfl_sum = 1.25`, `fix_top_subsidence = 1`, `ramp_sgs = 0`. One run each. The coarse runs had neither `cfl_sum` nor `fix_top_subsidence`, and
`fix_clip_water = 0`, so differences from them are not of resolution alone.

## The start

- Run A next to the same restart continued at 20 m, extremes every 0.5 s (A) for 60 s: the range of the Exner perturbation shrinks in the first 3 s in both and is then the same; the
  largest updraft grows smoothly from 9.15 to 10.1 m/s in A and changes between 8.7 and 9.4 in the control. Only domain extremes were looked at, not pressure maps.
- After 60 s, A averaged to 20 m correlates with the control at 0.998 for the liquid water path and 0.992 to 0.998 for w at 300, 1000 and 2000 m.
- The limits of the interpolation added 0.65% cloud water in A. The later version scales each species back to the mean of the coarse run (B: factor 0.994 for cloud water).
- Interpolated winds are not projected. An earlier refinement outside the model did that (BOMEX, 6.25 to 3.125 m, 22 Dec); the start here shows no need for it.

## How long until the fine grid is used

Spectrum of w at 1000 m in run B, m3/s2:

| Wavelength | 0 min | 1 min | 2 min | 5 min | 10 min |
|---|---|---|---|---|---|
| 100 m | 0.145 | 0.263 | 0.285 | 0.448 | 0.378 |
| 40 m | 0.00020 | 0.016 | 0.030 | 0.057 | 0.065 |
| 25 m | 0.00003 | 0.0026 | 0.0054 | 0.0099 | 0.0115 |
| 15 m | 0.0000016 | 0.00013 | 0.00029 | 0.00053 | 0.00053 |

Cloud amount takes longer. Run C (cover: liquid water path above 0.01 kg/m2):

| | Liquid water path, kg/m2 | Cover | Variance of w at 1000 m, m2/s2 |
|---|---|---|---|
| 20 m, 0 min | 0.0369 | 17.7% | 0.105 |
| 20 m, 10 min | 0.0417 | 21.0% | 0.130 |
| 20 m, 30 min | 0.0332 | 16.3% | 0.097 |
| 20 m, 60 min | 0.0357 | 15.6% | 0.103 |
| 40 m run at 25 h | 0.0358 | 15.7% | 0.106 |

In run B the path rises from 0.0275 to 0.0363 kg/m2 and the cover from 21 to 28% in its 10 minutes; how it goes on is not known. So the first 20 to 30 minutes after a refinement are no good for cloud statistics.
After an hour the arcs of C are where the 40 m run has them: the liquid water path correlates at 0.99 in means over 5 km and 0.83 over 640 m.

## Cost

| | A | B | C |
|---|---|---|---|
| Points per GPU | 2.6e7 | 3.3e7 | 2.6e7 |
| s/step, with clouds, without output | 0.853 | 1.145 | 0.752 |
| Mean time step, s | 0.74 | 0.311 | 1.28 |
| Reading and refining, s | 2 to 3 | 1.1 | 1.6 (157 GB file) |
| GPU memory, GiB of 64 | 11.9 | 13.9 | 11.2 |

For 32768 x 32768 x 1000 points (164 km, 5 m, 4 m in the vertical, 4 km deep) with the share per GPU of B, one simulated hour is 3.7 h on 4,096 nodes, 15,000 node-hours. Not tested:
weak scaling from 64 to 4,096 nodes with clouds (95% from 8 nodes in clear sky, [report 13](13_tera.md)), and the time step with the stronger updrafts of the large box.
Scaled by the number of points, a set of maps is 64 GB, a 3-D field 4.3 TB and a restart about 100 TB.

## Where the runs are

`F/teraview` on Frontier, F = `/lustre/orion/cli115/proj-shared/mahf708/cm1k`: `runs/`, `ana/` (pictures and spectra). Tests: `tests/io/refine_tests.cpp`, passed on 1 to 4 CPU ranks and on 1 and 4 GPUs.
PnetCDF 1.12.3 returned wrong values, without an error, for `ncmpi_get_varn` with overlapping boxes; the reader avoids them.
