# The 200 x 200 km LES at full size on Frontier

20 December 2026. Code: cm1k `d6137ee` plus the fix of PR 15 (now in main, `58d840d`). Single precision.

**Result: all three target grids run at full size on Frontier, with all physics.** From 1 to 4096 GCDs (512 nodes, 2.6e11 points) the
speed per GCD stays within 4%. A simulated day costs about 200 node-hours for grid A, 1,600 for B and 4,000 for C,
before any further tuning. On 256 nodes, B takes 6.5 h and C 16 h per day. These costs are estimates from short runs (60 steps
or fewer, clear sky, corrected for clouds); no simulated day has been run.

| Grid | Points | Spacing | Time step |
|---|---|---|---|
| A | 5000 x 5000 x 164 = 4.1e9 | 40 m, 24.3 m vertical | 2 s |
| B | 10000 x 10000 x 164 = 1.64e10 | 20 m, 24.3 m vertical | 1 s |
| C | 10000 x 10000 x 400 = 4e10 | 20 m, 9.95 m vertical | 1 s |

Setup: the RICO sounding and forcing with the physics switches of the MAGPIE runs (Morrison, RRTMG, `sfcmodel` 3, `tconfig` 2, moving
grid). It is **not** the MAGPIE case, whose code and inputs are not in this repository. The RICO sounding ends at 4 km, so the levels of
A and B fill 4 km; C has the 400 levels of a 20 m isotropic grid to 8 km squeezed into the same 4 km. The cost per point does not depend on the level
heights, the clouds do. 30 acoustic steps per step.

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

## Cost of a simulated day

Computed by `scripts/scaling/estimate.py` from the runs above. Assumptions:

- time steps as in the first table, for the whole day;
- cloudy steps cost 12% more than clear ones (measured on 8 GCDs, 2500 x 1250 x 164: 1.84 s at the start, 2.03 to 2.06 s from 18 to 46 minutes);
- radiation every 300 s; hourly snapshots and a restart file every 6 h. Files take 1 to 4% of the time.

Frontier:

| Grid | Nodes | Hours | Node-hours | Wall-time limit at this size |
|---|---|---|---|---|
| A | 8 | 25.8 | 206 | 2 h |
| A | 64 | 3.3 | 212 | 2 h |
| B | 64 | 24.1 | 1,544 | 2 h |
| B | 128 | 13.0 | 1,658 | 6 h |
| **B** | **256** | **6.5** | **1,676** | 12 h |
| B | 512 | 4.1 | 2,121 | 12 h |
| C | 128 | 31.9 | 4,078 | 6 h |
| **C** | **256** | **16.1** | **4,109** | 12 h |
| C | 512 | 10.0 | 5,141 | 12 h |

The limits are those of the `batch` partition in OLCF's guide (read 20 December): 2 h to 91 nodes, 6 h to 183, 12 h from 184. So 256 nodes suit B
and C: a day of B fits in one job, a day of C in two.

Perlmutter, **estimated** from one 80 GB A100 (625 x 625 x 164, 60 steps, same checksums as Frontier), 64 million points per GPU, files not counted, and 95% parallel
efficiency assumed. Larger A100 runs are queued and will replace this.

| Grid | Nodes | Main `dcbb821`: hours | Node-hours | Speed branch (not merged): hours | Node-hours |
|---|---|---|---|---|---|
| A | 16 | 15.8 | 252 | 10.9 | 174 |
| B | 64 | 31.1 | 1,988 | 21.2 | 1,359 |
| C | 157 | 30.9 | 4,850 | 21.1 | 3,315 |

Nodes with 40 GB A100s have slower memory and were not measured; they may be slower.

What could move these numbers:

- **The time step.** dt = 3 s on grid A costs 30% more per step and so 13% less per simulated time (5000 x 2500, 32 GCDs). Whether
  dt = 3 s is stable in the cloudy state was not tested. Strong updraughts may force a shorter step, above all with the 10 m levels of C.
- **Deeper and more organized clouds** than RICO's. Cloud clusters load some GPUs more than others; the 12% come from a small domain without them.
- **Radiation** is 1.5 to 3% of the cost at 300 s, and five times that at 60 s.

## Limits found

- A GPU could not hold more than 2^27 (134 million) points: the exact dry-mass sum stopped the run. Fixed in PR 15 (sums over blocks of levels, same bits).
- No other limit up to 40000 x 40000 x 164 points (2.6e11, 122 times 2^31) and 64 x 64 ranks.
- Files: largest tested 1.86 TB and 1024 ranks. Grid C's files (4 to 4.5 TB) and writing from more than 128 nodes were not tested.

## Open

- The MAGPIE case itself, and its cost with deeper convection.
- A run of some simulated hours at full size, with clouds, files and a restart chain.
- Double precision at this size, and strong scaling on Perlmutter.
- Where the time goes at 4 million points per GCD (halo exchange is the likely cause of the 77%; not measured).

## Where it is

`S = /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale`. Result lines in `S/logs/<name>.<job>.log`, model logs in `S/runs/<name>.<job>/`. The large files were
deleted after timing. Scripts in `scripts/scaling` (copies of `S/jobs`; `common.sh` holds the settings).

| Job | Nodes | What |
|---|---|---|
| 6204892 (`s1`) | 9 | Weak scaling to 64 GCDs, memory, cloudy run, files of A; `iotest.sh` and the memory limit after the fix ran on its idle nodes |
| 6204987 (`s2`) | 512 | Strong and weak scaling to 4096 GCDs, 11 minutes (92 node-hours) |
| 6205027 (`s3`) | 128 | Files of B, 3 minutes (6 node-hours) |
