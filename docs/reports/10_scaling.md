# The 200 x 200 km LES at full size on Frontier

20 December 2026. Code: cm1k `d6137ee` plus the fix of PR 15 for the scaling and file tables ("first version"); main at `e0cc786` (with the faster kernels
of PR 16) plus PR 17 for the costs. Single precision.

**Result: all three target grids run at full size on Frontier, with all physics.** From 1 to 4096 GCDs (512 nodes, 2.6e11 points) the
speed per GCD stays within 4%. Grid A ran for 6 simulated hours with clouds and rain in 43 minutes on 64 nodes. A simulated day costs
about 190 node-hours for grid A, 1,500 for B and 3,600 to 3,900 for C; on 256 nodes, B takes 5.9 h and C 14 h. The day of A is
extrapolated from those 6 hours, those of B and C from 60 steps with the cloud cost of A.

| Grid | Points | Spacing | Time step |
|---|---|---|---|
| A | 5000 x 5000 x 164 = 4.1e9 | 40 m, 24.3 m vertical | 2 s |
| B | 10000 x 10000 x 164 = 1.64e10 | 20 m, 24.3 m vertical | 1 s |
| C | 10000 x 10000 x 400 = 4e10 | 20 m, 9.95 m vertical | 1 s |

Setup: the RICO sounding and forcing with the physics switches of the MAGPIE runs (Morrison, RRTMG, `sfcmodel` 3, `tconfig` 2, moving
grid). It is **not** the MAGPIE case, whose code and inputs are not in this repository. The RICO sounding ends at 4 km, so the levels of
A and B fill 4 km; C has the 400 levels of a 20 m isotropic grid to 8 km squeezed into the same 4 km. The work per point and acoustic step does not depend
on the level heights, but the clouds do, and so can the time step and the number of acoustic steps (30 per step here). The sun is that of the stock RICO namelist
(36.68 N, 98.35 W, 15 May), not of Barbados, and `rad_full_sun` was off.

The same domain at 10 m (grid D, 3.2e11 points) came later and has [its own section](#the-same-domain-at-10-m-grid-d).

## Memory

Peak on one GCD (64 GB; 65,520 MiB), by subdomain with 164 levels:

| Subdomain | Points | Measured MiB |
|---|---|---|
| 400 x 400 | 26 million | 16,286 |
| 625 x 625 | 64 million | 30,753 |
| 800 x 800 | 105 million | 46,311 |
| 900 x 900 | 133 million | 56,893 |
| 1000 x 1000 | 164 million | runs; peak not recorded |
| 1015 x 1015 | 169 million | out of memory |

On an 80 GB A100 (speed thread, one rank) 1100 x 1100 (198 million) fits with a peak of 78,047 of 81,920 MiB, and 1150 x 1150 does not. On 40 GB,
750 x 750 (92 million) fits; larger ones slow the radiation down (report [11](11_a100_speed.md)).

Fewest GPUs, **estimated** from a count of the arrays (93 three-dimensional ones, `memory.py`). The count is 4 to 6% below the measured peaks,
so leave some room. The smallest counts run were A on 32, B on 256 and C on 640 GCDs.

| Grid | Frontier GCDs (nodes) | A100 80 GB (nodes) | A100 40 GB (nodes) |
|---|---|---|---|
| A | 26 (4) | 21 (6) | 45 (12) |
| B | 104 (13) | 81 (21) | 178 (45) |
| C | 253 (32) | 198 (50) | 436 (109) |

## Weak scaling

625 x 625 x 164 per GCD, 60 steps. Seconds per step without radiation, and seconds per radiation call:

| GCDs | Nodes | Points | s/step | Radiation call | Speed per GCD |
|---|---|---|---|---|---|
| 1 | 1 | 6.4e7 | 1.787 | 9.29 | 100% |
| 8 | 1 | 5.1e8 | 1.814 | 9.29 | 99% |
| 16 | 2 | 1.0e9 | 1.845 | 9.28 | 97% |
| 32 | 4 | 2.1e9 | 1.843 | 9.29 | 97% |
| 64 (A) | 8 | 4.1e9 | 1.844 | 9.29 | 97% |
| 256 (B) | 32 | 1.6e10 | 1.802 | 9.30 | 99% |
| 512 | 64 | 3.3e10 | 1.806 | 9.30 | 99% |
| 1024 | 128 | 6.6e10 | 1.802 | 9.30 | 99% |
| 2048 | 256 | 1.3e11 | 1.806 | 9.30 | 99% |
| 4096 | 512 | 2.6e11 | 1.805 | 9.30 | 99% |

Rows to 64 GCDs are from job s1, before the faster solver of PR 14 was in the binary but with its loop tiles; the others from job s2 with it. With the s2 version, 1 and 64 GCDs
gave 0.2 and 2% less time than in the table. One run per row.

## Strong scaling

| Grid | GCDs | Nodes | Points per GCD | s/step | Radiation call | Efficiency |
|---|---|---|---|---|---|---|
| A | 32 | 4 | 1.3e8 | 3.739 | 18.48 | 100% |
| A | 64 | 8 | 6.4e7 | 1.844 | 9.29 | 101% |
| A | 128 | 16 | 3.2e7 | 0.876 | 4.65 | 107% |
| A | 256 | 32 | 1.6e7 | 0.468 | 2.33 | 100% |
| A | 512 | 64 | 8.0e6 | 0.234 | 1.29 | 100% |
| B | 256 | 32 | 6.4e7 | 1.802 | 9.30 | 100% |
| B | 512 | 64 | 3.2e7 | 0.876 | 4.65 | 103% |
| B | 1024 | 128 | 1.6e7 | 0.471 | 2.33 | 96% |
| B | 2048 | 256 | 8.0e6 | 0.235 | 1.29 | 96% |
| B | 4096 | 512 | 4.0e6 | 0.147 | 0.58 | 77% |
| C | 640 | 80 | 6.3e7 | 1.763 | 9.68 | 100% |
| C | 1024 | 128 | 3.9e7 | 1.156 | 6.40 | 95% |
| C | 2048 | 256 | 2.0e7 | 0.575 | 3.19 | 96% |
| C | 4096 | 512 | 9.8e6 | 0.355 | 2.07 | 78% |

Efficiency is for the mix of a simulated day (below), without files. Speed holds down to about 8 million points per GCD for A and B;
on 512 nodes it falls to 77%.

**Same bits.** Runs of one grid on different numbers of GCDs end with equal state checksums: A on 32 to 512, B on 256 to 4096, C on 640 to 4096.

## Faster kernels (PR 16 and 17)

PR 16 rewrote the acoustic, advection, radiation and microphysics loops for the A100 (report [11](11_a100_speed.md)). Job 6205613 ran the first version and
main on the same nodes, 60 clear steps each. Seconds per step without radiation, and per radiation call:

| Grid | GCDs | First version | Main | Radiation, first | Main | Speed-up, step |
|---|---|---|---|---|---|---|
| A | 64 | 1.797 | 1.519 | 9.29 | 4.52 | 1.18 |
| A | 128 | 0.877 | 0.748 | 4.65 | 2.23 | 1.17 |
| A | 512 | 0.235 | 0.185 | 1.29 | 0.64 | 1.27 |
| B | 256 | 1.798 | 1.529 | 9.29 | 4.53 | 1.18 |
| B | 1024 | 0.476 | 0.382 | 2.33 | 1.15 | 1.25 |
| B | 2048 | 0.235 | 0.185 | 1.29 | 0.64 | 1.27 |
| C | 1024 | 1.155 | 0.966 | 6.40 | 3.02 | 1.20 |
| C | 2048 | 0.577 | 0.448 | 3.19 | 1.50 | 1.29 |

With radiation every 30 steps, as timed, the gain is 1.26 to 1.37. All checksums are the same for both versions.

**Clouds.** With PR 16 alone, cloudy steps of grid A gained only 12%, because the cloud kernel (`morrison_driver`) took 1.4 times as long as before. Its lambda held the list of cloudy
columns before the `Column` struct. ROCm 7.1.1 then compiled `micro()` with 2951 stack accesses instead of 664. PR 17 puts the `Column` first. One GCD, 800 x 400 x 164, cloudy state after 2 h,
two runs each (jobs 6205818, 6205850): 278 and 282 ms per step with PR 16, 197 and 191 with PR 17, 204 to 212 with the old microphysics file. Thread blocks of 64 to 256 make
no clear difference; 32 is slower.

Grid A for 6 h with dt = 2 s on 512 GCDs (job 6205857) has the checksums of the first version at all 360 outputs. Mean s/step, radiation every 300 s included:

| Hour | First version | PR 16 | PR 16 and 17 |
|---|---|---|---|
| 1 | 0.273 | 0.236 | 0.224 |
| 2 | 0.282 | 0.251 | 0.235 |
| 6 | 0.284 | not run | 0.241 |

**Tests** (jobs 6205612 for PR 16, 6205856 for both): all 18 ctest entries three times in each precision; BOMEX, RICO, supercell and dynz stages in single precision 351/351, 351/351, 348/348 and
99/99 identical to the Fortran, in double within 2e-10; BOMEX on 1 GCD and RICO on 4 from cm1k's own start 36/36 identical each; 12 restarts on other rank counts identical. Memory is unchanged: 1000 x 1000 x 164
fits on a GCD, 1015 x 1015 does not.

## Files

| Grid, nodes | File | Size | Layout | Time | Rate |
|---|---|---|---|---|---|
| A, 8 | snapshot | 413 GB | one file, 32 stripes | 42 s | 10 GB/s |
| A, 8 | snapshot | 413 GB | 8 files, 8 stripes each | 38 to 39 s | 11 GB/s |
| A, 8 | restart | 465 GB | one file, 16 stripes | 44 s | 11 GB/s |
| A, 8 | restart | 465 GB | one file, 128 stripes | 61 s | 8 GB/s |
| B, 128 | snapshot | 1,654 GB | one file, 128 stripes | 16, 18 s | 90 to 102 GB/s |
| B, 128 | snapshot | 1,654 GB | 16 files, 16 stripes each | 12 s | 132 to 141 GB/s |
| B, 128 | restart | 1,861 GB | one file, 128 stripes | 22 s | 85 GB/s |
| B, 128 | restart | 1,861 GB | one file, 64 stripes | 32 s | 58 GB/s |

One to four stripes per node did best; 128 stripes on 8 nodes were slower. Splitting snapshots saves about 10% of the time on 8 nodes and 30% on 128. Reading a restart took 7 s for both grids, but on the nodes that
had just written it, so the page cache probably helped. Continued runs have the checksum of the straight run (both grids). Statistics cost 0.1 s per write, profiles 0.4 to 0.6 s.

Volume matters more than time: hourly snapshots with all these fields are **9.9 TB per simulated day for A, 40 TB for B and 97 TB for C** (C by
point count, not written). One restart file is 0.5, 1.9 and 4.5 TB.

## Six hours of grid A with clouds: time steps of 2 and 3 s

Job 6205105, first version, 64 nodes (512 GCDs) per run, radiation every 300 s, profiles every 600 s. One run with dt = 2 s, stopped after 3 h and
continued from its restart file; one with dt = 3 s in one piece.

| | dt = 2 s | dt = 3 s |
|---|---|---|
| Wall time for 6 h, with start and files | 1540 + 1555 s = 52 min | 2593 s = 43 min |
| s/step in hour 6, radiation included | 0.284 | 0.359 |
| Largest Courant number | 0.93 | 1.32 |
| Largest updraught, downdraught (m/s) | 11.2, -8.4 | 10.7, -8.7 |
| Hour 6: cloud cover | 16.2% | 16.3% |
| Hour 6: cloud, rain water path (g/m2) | 14.2, 0.81 | 14.4, 0.80 |
| Hour 6: surface rain (mm/day) | 0.045 | 0.040 |
| Hour 6: latent, sensible heat flux (W/m2) | 148.4, 7.65 | 148.4, 7.65 |

Hour by hour, cloud cover, cloud water path and the surface fluxes of the two runs agree within 2%. Rain differs more: the rain water path by
up to 9%, surface rain by up to 20%, with either sign. It grows fast and comes from few clouds. Without an ensemble we cannot say whether that is the time step or chance. dt = 3 s was stable for these 6 h, with the Courant number still rising; it needs 16% less
wall time. The run with dt = 2 s had a snapshot of 413 GB in 7.8 s and a restart file of 465 GB in 9.3 s (64 stripes, 50 GB/s).

**It is chance (20 Dec, issue 32).** Ensembles on a smaller domain of the same spacing (320 x 320 x 164 points at 40 m, 12.8 km, 6 h, radiation every
300 s, moving grid; one CPU node per run): 6 members with dt = 1 s, 8 with 2 s, 8 with 3 s. Means over hours 2 to 6, with the standard error of the mean:

| | dt = 1 s | dt = 2 s | dt = 3 s |
|---|---|---|---|
| Cloud water path (g/m2) | 12.55 ± 1.4% | 12.54 ± 1.3% | 12.56 ± 0.6% |
| Cloud cover (columns with liquid) | 0.160 ± 0.9% | 0.163 ± 0.6% | 0.164 ± 0.5% |
| Rain water path (g/m2) | 0.38 ± 14% | 0.42 ± 31% | 0.30 ± 12% |
| Surface rain at 6 h (mm) | 0.0021 ± 26% | 0.0031 ± 65% | 0.0015 ± 33% |
| Latent heat flux (W/m2) | 153.5 | 153.7 | 153.7 |
| Boundary layer depth (m) | 1426 | 1421 | 1429 |

Rain varies by 30% to 100% from member to member, so the 9% and 20% of the single pair above are well inside chance. No difference from dt = 2 s
reaches two standard errors; the largest are cloud cover with dt = 1 s (-1.9%, t = -1.8) and the boundary layer depth with dt = 3 s (+0.6%, t = 1.6).
The time step does not change these statistics measurably. This small domain rains too little to say more about rain itself; a larger ensemble or a
longer, rainier run would. Pool tasks `74-issues-dt-*`, runs in `/pscratch/sd/m/mahf708/cm1port/issues/dt/`, summary `dt.py`.

## Cost of a simulated day

Computed by `scripts/scaling/estimate.py` from the runs above. Assumptions:

- time steps as in the first table, for the whole day;
- cloudy steps cost 27% more than clear ones and a cloudy radiation call 35% more: hour 6 of grid A with PR 17 against the clear run on the same number of
  GCDs. (It was 16% in the first version, whose clear steps were slower);
- radiation every 300 s; hourly snapshots and a restart file every 6 h. Files take 1 to 4% of the time.

Frontier:

| Grid | Nodes | Hours | Node-hours | Wall-time limit at this size |
|---|---|---|---|---|
| A | 8 | 24.0 | 192 | 2 h |
| A | 64 | 3.0 | 189 | 2 h |
| B | 32 | 47.6 | 1,523 | 2 h |
| B | 128 | 11.9 | 1,526 | 6 h |
| **B** | **256** | **5.9** | **1,501** | 12 h |
| C | 128 | 30.1 | 3,857 | 6 h |
| **C** | **256** | **14.2** | **3,628** | 12 h |

That is 10 to 16% less than with the first version. On 512 nodes the first version kept 77% of its efficiency; the new one was not run there.

The limits are those of the `batch` partition in OLCF's guide (read 20 December): 2 h to 91 nodes, 6 h to 183, 12 h from 184. So 256 nodes suit B
and C: a day of B fits in one job, a day of C in two.

Perlmutter, 64 million points per GPU, files not counted. Grid A on 64 A100 was measured by the speed thread with the code of PR 16 (60 clear steps, 0.843 s/step with radiation every 60 s;
checksums equal Frontier's). The extra cost of clouds is Frontier's, not measured on A100s at this size. B and C are **projected** from A, assuming flat weak scaling as on Frontier.

| Grid | Nodes | Hours | Node-hours |
|---|---|---|---|
| A | 16 | 11.7 | 187 |
| B | 64 | 23.1 | 1,478 |
| C | 157 | 23.0 | 3,605 |

Nodes with 40 GB A100s have slower memory and were not timed at this size; they may be slower.

What could move these numbers:

- **The time step.** dt = 3 s on grid A saves 16%. Strong updraughts may force a shorter step, above all with the 10 m levels of C: at 11 m/s and
  1 s the vertical Courant number there is already 1.1.
- **Deeper and more organized clouds** than RICO's. Cloud clusters load some GPUs more than others; 6 h of RICO have few of them.
- **Radiation** is 1 to 3% of the cost at 300 s, and five times that at 60 s.

## The same domain at 10 m: grid D

20000 x 20000 x 800 = **3.2e11 points**, 10 m horizontally, 4.975 m vertically (again 4 km of RICO), time step 0.5 s with 30 acoustic steps. Single precision, main before
PR 18, 60 clear steps (30 on 256 nodes), radiation every 30. Jobs 6206780 (one node with the subdomains of each size), 6206794 and 6207297 (full size).

**It runs, with all physics, on 256 to 2048 nodes.** At its best size, 1024 nodes, a simulated day costs about **60,000 node-hours and 59 hours** of wall time, 17 times grid C.

| Nodes | GCDs | Points per GCD | Memory per GCD (MiB of 65,520) | s/step | Radiation call | Day: hours | Day: node-hours |
|---|---|---|---|---|---|---|---|
| 256 | 2,048 | 1.56e8 | 65,495 | 4.10 | 26.1 | 256 | 65,500 |
| 512 | 4,096 | 7.8e7 | 36,337 | 1.98 | 9.4 | 124 | 63,700 |
| **1024** | 8,192 | 3.9e7 | 21,499 | 0.91 | 5.1 | **59** | **60,300** |
| 2048 | 16,384 | 2.0e7 | 14,011 | 0.59 | 2.6 | 39 | 80,800 |

- **Smallest size:** 256 nodes work, but without any room: the radiation had to halve its blocks to fit. Take 512 or more.
- **Files:** one snapshot of all fields is 32 TB and a restart file 36 TB (by point count, not written). Hourly snapshots and four restart files make 920 TB per simulated
  day, so a real run needs the maps, statistics and profiles, and few 3-d fields. The hours above assume 85 GB/s; files are then 1 to 8% of the time.
- **Queue:** the limit is 12 h per job at these sizes, so a day is 5 jobs or more on 1024 nodes.
- **Integers:** every product of global sizes in the code is 64-bit or floating point, and no count per GCD passes 2^31. The exact dry-mass sum holds up to 5.5e11 kg/m3 x points; this grid has
  3.1e11. A larger one (more than 5e11 points) needs a wider sum.
- **Cost of clouds** is taken from grid A, as for B and C. The time step was stable for 30 s of simulated time only. With 11 m/s updraughts the vertical Courant number would be 1.1, as for C.

### One run gave a wrong result

The state checksums on 2048, 1024 and 256 nodes are equal. The first run on 512 nodes (job 6206794) had **others at step 30 and 60**, without any error message. 47 of the 111 statistics differed, by
1e-7 to 1e-5 of their values in most cases. It started from the same state, so the error came in the first 30 steps. What we checked:

| Test | Result |
|---|---|
| Two more runs on 512 other nodes, one on 1024, checksum every step (job 6207297) | all 61 checksums equal, and equal to the good runs at step 60 |
| The same subdomain shapes on 1250 x 1250 columns, 1, 2 (three times) and 4 nodes, checksum every step (job 6207296) | all equal |

So it is not the size, the decomposition or an overflow. It was one event among 4,096 GCDs: a faulty GPU, memory or message, or a rare race in software; we can't tell which. The dry-mass
correction is global and carries any local error to the whole domain within a step, so the place is not visible. Job 6207344 (queued) tests the same 512 nodes one by one.

The difference is far below what turbulence does by itself, and the next one may not be. **A long run needs a guard**: compute a piece of it twice on other nodes from a restart file and compare
checksums, or at least watch for jumps in the maxima.

## Limits found

- A GPU could not hold more than 2^27 (134 million) points: the exact dry-mass sum stopped the run. Fixed in PR 15 (sums over blocks of levels, same bits).
- No other limit up to 20000 x 20000 x 800 points (3.2e11, 149 times 2^31) and 128 x 128 ranks (2048 nodes).
- Files: largest tested 1.86 TB and 1024 ranks. Grid C's files (4 to 4.5 TB) and writing from more than 128 nodes were not tested.

## Open

- The wrong run on 512 nodes (above): which node or message, and how often it happens.
- The MAGPIE case itself, and its cost with deeper convection.
- The same with grids B and C.
- Double precision at this size, and strong scaling on Perlmutter.
- The efficiency of the faster kernels on 512 nodes (77% is the first version's).
- The same with the sun of Barbados and `rad_full_sun = 1`.
- Where the time goes at 4 million points per GCD (halo exchange is the likely cause of the 77%; not measured).

## Where it is

`S = /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale`. Result lines in `S/logs/<name>.<job>.log`, model logs in `S/runs/<name>.<job>/`. Other large files were
deleted after timing. Scripts in `scripts/scaling` (copies of `S/jobs`; `common.sh` holds the settings).

| Job | Nodes | What |
|---|---|---|
| 6204892 (`s1`) | 9 | Weak scaling to 64 GCDs, memory, cloudy run, files of A; `iotest.sh` and the memory limit after the fix ran on its idle nodes |
| 6204987 (`s2`) | 512 | Strong and weak scaling to 4096 GCDs, 11 minutes (92 node-hours) |
| 6205027 (`s3`) | 128 | Files of B, 3 minutes (6 node-hours) |
| 6205105 (`s4`) | 128 | Grid A for 6 h with dt 2 s and 3 s, 52 minutes (110 node-hours). The table above came from commands that were not kept; `cmp_dt.py`, rewritten on 20 Dec, computes the same quantities and was tested on BOMEX only. The last snapshot (414 GB) is kept: `S/runs/s4.6205105/dt2b/cm1out_000002.nc` |
| 6205613 (`s5`) | 256 | First version against PR 16, two cloudy hours, memory, 17 minutes (72 node-hours) |
| 6205857 (`s6`) | 64 | Grid A for 6 h with PR 17, 43 minutes (46 node-hours) |
| 6206780 (`s7`) | 1 | Memory and speed with the subdomains of grid D |
| 6206794 (`s8`) | 2048 | Grid D on 2048, 1024, 512 and 256 nodes, 4 minutes (134 node-hours) |
| 6207296, 6207297 (`s9`, `s10`) | 4, 1024 | Repeats to find the wrong checksum (76 node-hours) |
| 6207344 (`s11`) | 512 | The 512 nodes of the wrong run, one by one (queued) |
| 6205612, 6205856 (`val16`) | 3 | Tests of PR 16 and of PR 16 with 17; results in `S/runs/val_<job>` |
| 6205671, 6205749, 6205818, 6205850 (`morr`, `morr2`) | 1 | Variants of the cloud kernel; the cloudy state is `S/runs/cloudy_state` |
