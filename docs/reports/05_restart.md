# Restart files

**Result.** A run that stops and continues from a restart file gives the same bits
as a run that never stopped, on any number of MPI ranks. This holds for full BOMEX
and RICO, in single and double precision, on CPU and on A100s, and for a run with
1.1 billion points. In single precision, a file written on CPU also continues on
A100s with the bits of the CPU run. A file of 8.4 billion points (783 GB) takes 45 s to
write from 32 GPU nodes and 88 s to read.

How to use it: [STATE.md](../STATE.md), "Restart".

## Design

- One CDF-5 netCDF file per restart, through PnetCDF (choice of library:
  [DESIGN.md](../DESIGN.md), "Files"). All ranks write it together.
- The file holds only owned points, at working precision. Halos are exchanged after
  reading. So the file does not depend on the decomposition, and two files can be
  compared directly.
- Every array has a checksum that depends on each bit and on each point's global
  position. It is computed from the model's memory before writing and checked after
  reading, on the device. The clock, the reference dry mass, the options and the
  processes' scalars share one more checksum.
- Every process declares its fields as carried or derived. A field that is in
  neither list stops the run at its start, because a forgotten field would make
  restarts silently inexact.
- With all physics of RICO, the file holds 87 arrays: 23 in 3-d, the rest surface
  fields and columns. The sub-grid turbulence stores nothing: its fields are
  recomputed from the state, which saves 11 3-d arrays.

## Files in parts, and in the background (20 Dec)

- `--restart-files N` splits a restart into N files (bands of rows), `restart_NNNNNNNN_part0000.nc` and so on. Any number of ranks can
  read them: give `--restart-file` the name without `_partNNNN`. Every part holds the number of parts and an identifier of the
  restart, so parts of different restarts cannot be mixed.
- The first part is removed first and renamed last. Without it the others are not read, so a killed run leaves either a complete restart or none under that name.
- `--background-io` copies what is to be written into the memory of the node and goes on. One thread per rank writes, for restarts and snapshots. If the
  node has too little free memory for the copy, the model waits for the write as before. It needs an MPI with `MPI_THREAD_MULTIPLE`.
- An error in the thread stops the run at the next output, and at the end at the latest.

## Same bits after a restart

"Identical" means that the checksums of all arrays, the step, the time and the dry
mass in the two files at the last step are equal.

| Case | Straight run | Restarted at, up to step | Restarted on | SP | DP |
|---|---|---|---|---|---|
| Dry BOMEX, 41 arrays | 16 CPU ranks | 50, 100 | 1, 6, 16, 24 CPU ranks | identical | identical |
| BOMEX with Morrison, no turbulence, 56 | 16 CPU ranks | 50, 100 | 1, 6, 16, 24 CPU ranks | identical | identical |
| Full BOMEX, 87 | 64 CPU ranks | 400, 800 | 48, 16 CPU ranks | identical | identical |
| Full RICO, 87 | 64 CPU ranks | 600, 900 | 48, 16 CPU ranks | identical | identical |
| Dry BOMEX; with Morrison | 4 A100 | 50, 100 | 1, 3, 4, 8 A100 | identical | identical |
| Full BOMEX, 87 | 4 A100 | 400, 800 | 1, 3, 8 A100 | identical | identical |
| Full RICO, 87 | 4 A100 | 600, 900 | 1, 3, 8 A100 | identical | identical |
| RICO on a moving grid (`imove = 1`, `sfcmodel = 3`), 87 | 64 CPU ranks | 600, 900 | 48, 16 CPU ranks | identical | identical |
| The same | 4 A100 | 600, 900 | 1, 3, 8 A100 | identical | identical |
| Full RICO physics, 3584 x 3072 x 100 | 16 A100 | 2, 4 | 12 A100 | identical | not run |
| Full BOMEX and RICO, CPU file continued on A100 | 64 CPU ranks | as above | 4 A100 | identical | differs |

In double precision, CPU and A100 runs differed at round-off without any restart, so the last row was
expected. The cause, the GPU's math functions, is fixed since ([report 12](12_audit.md)); the test was not repeated.

Each snapshot that BOMEX wrote after the restart has the same bytes as that of the
straight run.

Unit tests (`tests/io/restart_tests.cpp`, 1 and 4 ranks then; 1 to 4 since report 12) also check that a run
refuses: a changed value in a field, a column or the header, another grid, a missing
process, an undeclared or late field, a field that is too small, and ranks that
disagree. Removing the halo of a carried field, a carried sum or a scalar makes the
tests fail, as it should.

## Speed

All numbers are measured on `$PSCRATCH` on 19 Dec 2026, on a shared file system:
repeated runs differ by about 10%. Times include the checksums and the close.

| Nodes | File | Stripes | Write | Read |
|---|---|---|---|---|
| 8 CPU, 32 ranks | 51 GB | 1 (directory default) | 0.83 GB/s | 1.7 GB/s |
| | | 16 | 6.5 to 6.6 | |
| | | 32 | 7.0 to 7.1 | |
| | | 64 | 6.2 to 6.5 | 7.2 |
| 4 GPU, 16 ranks | 103 GB | 16 | 3.0 to 3.2 | |
| | | 32 | 3.0 | |
| | | 64 | 2.6 to 2.8 | 2.5 (3 nodes) |
| | | 128 | 2.3 | |
| 32 GPU, 128 ranks | 783 GB | 64 (the code's choice) | 17.3 (2 writes) | |
| | | 128 | 20.6 | |
| | | 200 | 14.8 | |
| 31 GPU, 124 ranks | 783 GB | 64 | 8.6 | 8.9 |

- One stripe is eight times slower, so the code sets the stripes itself: one per GB,
  at most four per node and at most 128 (64 until 20 Dec). Snapshots follow the same rule. `--io-hint striping_factor=N` overrides it.
- More aggregators, larger buffers and shared locks changed nothing (within 5%).
- On few nodes the rate grows with the number of nodes.
- Full size (job 63506458): 10240 x 8192 x 100 points with the RICO physics on 128 A100s. The run restarted on
  124 A100s is identical to the one on 128 (88 arrays). 124 ranks (31 x 4) wrote at half the rate of 128 (8 x 16); the cause is not known.
- 128 stripes were 19% faster than 64 here, in one test, and 45% faster on 128 Frontier nodes ([report 10](10_scaling.md)).

## Limits

- `Model::write_dump` remains for comparisons with the Fortran. It cannot hold
  scalars, and a multi-rank dump needs the same decomposition.
- With an adaptive time step two things were not in the file until 20 Dec: the length of the last step, which only the statistics
  show, and the radiation interval if a step was ever longer than `dtrad` ([report 12](12_audit.md)).
- If a run changes the time step or a scheme's options at a restart, it continues
  with a warning. The grid cannot change.
- The file is not CM1's restart format, and CM1 cannot read it.
- Memory that a process does not register is not checked by the code.

## Review

codex and agy read the design and the code. Fixed from it: the clock and the dry mass
were not covered by a checksum, changed options were silent, array bounds were not
checked, an error on one rank could leave the others waiting, halo buffers could be
freed while the GPU still read them, and a model could step after a failed restart.

## Where it is

`W = /pscratch/sd/m/mahf708/cm1port/restart`: `cases/` (scripts and runs), `bw/` (speed),
`logs/` (builds, unit tests), `review/`. CPU: pool tasks 63 to 68 `-restart-` and debug jobs
63505866, 63506187, 63506705, 63507000, 63507141, 63508847. GPU pool tasks: `78-cm1k-restart-bw4`,
`79-cm1k-restart-*`, `80-cm1k-restart-hints`. That pool bills e3sm_g.
