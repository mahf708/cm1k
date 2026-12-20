# Dynamics core: one step and 100 steps against the Fortran (19 Dec 2026)

## What was tested

The C++ port of `solve1`, `solve2` and `solve3` (RK3, acoustic steps, WENO5,
vertically implicit pressure solver, damping, forcing, dry-mass correction,
periodic halos) against cm1-ucla `78c10fc` built with GNU 14.3,
`-ffp-contract=off`.

| Case | Grid | Physics in the Fortran run | Test |
|---|---|---|---|
| bomex | 64 x 64 x 75 | all (Morrison, TKE, surface) | each part of steps 1, 2, 10, 100 from the Fortran's input |
| rico | 128 x 128 x 100 | all | same |
| dyn | 64 x 64 x 75 | dynamics and large-scale forcing only, warm bubble | same, plus a free run of 100 steps |
| dynz | 64 x 64 x 56, stretched | as dyn | same as dyn |

"Each part": the tendencies (dyn and dynz), the three RK stages, and the end of
the step start from the Fortran's dumped input and are compared with its dumped
output. In bomex and rico the tendencies of the physics that is not ported yet
are read from the dump. All owned points of all prognostic fields, `ppx`, `rr`,
`rf` and the microphysics history are compared. There is no figure: the single
precision differences are zero everywhere.

## Results

Single precision, the production precision (measured):

| Where | Field comparisons identical bit for bit |
|---|---|
| CPU, 1 rank, 4 cases | 540 of 540 (stages), 48 of 48 (100-step runs) |
| CPU, 6 ranks, against 6-rank Fortran dumps | 270 of 270, 24 of 24 |
| CPU, 4, 6 and 12 ranks, 100-step runs | all; same state checksum as 1 rank |
| A100, 1 GPU, 4 cases | 540 of 540, 48 of 48 |
| A100, 4 GPUs, 100-step runs | 48 of 48; same state checksum as the CPU |

Double precision (measured): all comparisons within 2e-10 of the field's
maximum, or within 4 units of round-off of 1 for Exner perturbations. After 100
steps of dyn on CPU, w differs by 5.5e-14 m/s (maximum 0.32 m/s). Two causes:
the port sums the dry mass exactly while the Fortran rounds in loop order, and
on the GPU `pow` rounded differently. Both are settled since: with an exact sum in the
Fortran and glibc's `exp`, `log` and `pow` on the GPU the bits are equal ([report 12](12_audit.md)). Results do not depend on the number of
ranks or GPUs (equal checksums for 1, 4, 6, 12 ranks; 1 and 4 GPUs).

**Verdict: pass.** Not tested here, but later: cloudy states (reports [03](03_driver.md), [04](04_turbulence_surface.md)),
many nodes ([03](03_driver.md)) and the full domain ([10](10_scaling.md)).

Speed at the time (it is 1.3 to 1.7 times higher now, [report 11](11_a100_speed.md)): dynamics with one water species, grid-point steps per second (measured,
60 steps, dyn tiled to a larger domain, A100 SXM4 40 GB):

| Precision | Points per GPU | GPUs | Seconds per step | Point-steps/s per GPU |
|---|---|---|---|---|
| single | 19.7 million | 1 | 0.166 | 1.19e8 |
| single | 44.2 million | 1 | 0.369 | 1.20e8 |
| single | 44.2 million | 4 (one node) | 0.371 | 1.19e8 |
| double | 19.7 million | 1 | 0.291 | 0.68e8 |

Another pool node (nid200401) gave 1.33e8 in single precision with the first
build; on one and the same node that build and the final one are equally fast.
Letting the compiler fuse multiply-adds gained less than 1%.

## Notes on the Fortran

- `nx*ny*nz` in the dry-mass correction is a default integer. It overflows
  above 2^31 points, so the 200 km case needs a fix there if it is ever run with
  the Fortran. The port uses double.
- With `ptype >= 1`, `solve2` saves `qpten` before the dry-mass correction and
  `solve3` takes the difference after it. The "microphysics" pressure tendency
  therefore contains the mass correction, even without clouds (9e-9 per s in
  bomex). It is subtracted again at the end of the next RK loop. The port
  reproduces this.

## Open problems and follow-ups

- Each field and face of a halo exchange is its own GPU kernel, with a global
  fence per exchange. With ten species it costs 15 to 22 ms per step on 4 or 64 A100s (report 11).
- Done since: the tridiagonal matrix of the acoustic solver is factored once per RK stage (report 11).
- Memory: 93 3-d arrays with all physics; measured peaks in reports 10 and 11.
- WENO5 keeps the Fortran's double-precision weights.

## Where the files are

`W = /pscratch/sd/m/mahf708/cm1port`. Fortran dumps and the script that makes
them: `W/runs/stage_dump` (`case.sh`). Oracle with stage dumps: `W/dyncore/oracle`
(branch `stage-dumps`, `da0fa5b`). CPU logs: `W/dyncore/validate/final2`, task
`65-dyncore-final2-cpu.sh` in job 63493515. GPU logs: `W/dyncore/gpu/final2`,
task `77-cm1k-dyncore-final2.sh` in job 63451190 (GPU pool); same-node timing
comparison `78-cm1k-dyncore-ab.sh` in job 63477751. Reviews: `W/dyncore/review`.
