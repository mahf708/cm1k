# Design and porting conventions

## Direction

Take cues from E3SM's EAMxx (Kokkos through EKAT, physics as processes with
declared inputs and outputs, fields owned by a manager, grids as objects) but
keep CM1's structure where it serves the port. Pieces that could later move
into E3SM (for example the LES dynamical core or the 1.5-order TKE scheme)
should sit behind interfaces that do not depend on CM1's global state.

## Conventions (from the earlier cm1k, kept)

- **Same names and indices as the Fortran.** Arrays are `FArray<Rank>` with
  Fortran bounds and LayoutLeft (i fastest): `ua(i,j,k)` in C++ is `ua(i,j,k)`
  in Fortran. Keep variable and routine names so the two read side by side.
- **Loops.** `!$omp parallel do` nests become `Kokkos::parallel_for(box3(...))`
  with inclusive Fortran bounds. Vertical recurrences are a `parallel_for` over
  columns with a serial `k` loop inside.
- **Round-off parity.** Keep the Fortran's operation order and parentheses.
  No FMA contraction (`-ffp-contract=off`), no fast-math. `exp`, `log` and `pow` come
  from `share/cm1k_libm.hpp`, which gives glibc's bits on GPUs in both precisions.
- **Options fail loudly.** An unported namelist value throws; it never silently
  runs something else. Unknown names and malformed numbers throw too. Output switches
  for variables that are not ported give a message at the start of the run.
- **Kernels are device-safe.** Use `Kokkos::` math, capture by value, no
  virtuals or host containers in kernels.

## State layout and plugging in a component

[STATE.md](STATE.md) is the contract: array bounds and staggering, species
order, time levels, the order of one step, which halo points are valid, the
`Process` hooks, and the rules for kernels. Read it before porting a component.

## Files: PnetCDF

Parallel output goes through PnetCDF (`src/cm1k/io/cm1k_ncfile.hpp`). The build
finds it through `cmake/FindPnetCDF.cmake`; `CM1K_ENABLE_PNETCDF` is on when MPI
is on and the library is there (`module load cray-parallel-netcdf` on Perlmutter,
`libpnetcdf-dev` on Ubuntu). Without it the model still builds, and opening a
netCDF file throws.

Why this library: the files are ordinary netCDF, so the tools that read CM1's
output read cm1k's. Write rates on 16 Perlmutter CPU nodes (64 ranks, 56.6 GB in
5 variables, 3 repeats, 19 Dec 2026, `$PSCRATCH/cm1port/io/bench`):

| library | 16 Lustre stripes | 64 stripes |
|---|---|---|
| PnetCDF 1.12.3, one file | 10.8-11.2 GB/s | 15.4-15.7 GB/s |
| netCDF-4 (parallel HDF5), one file | 11.0-11.5 | 15.9-16.2 |
| ADIOS2 2.10.2 BP5, 16 or 64 subfiles | 10.8-11.0 | 38.7-39.5 |

ADIOS2 is 2.5 times faster with many files, but every analysis script would need
its reader, or a conversion that reads and writes everything again. netCDF-4 is
as fast as PnetCDF, but brings HDF5 along, and a run killed while it writes can
leave a file that does not open. So PnetCDF.

Rules:
- Collective calls only. The same test with independent writes did not finish in
  10 minutes.
- CDF-2 (64-bit offset) while one record of every variable is below 4 GiB, CDF-5
  above. CDF-5 needs netCDF 4.4 or later to read.
- One variable per call, through a small device buffer, so output needs little
  GPU memory.
- `NcFile::put` converts to double itself when the variable is double. Perlmutter's
  PnetCDF 1.12.3.13 writes zeros there, without an error, if it has to convert
  (found by the unit test). Do not call `ncmpi_put_*` directly.

- One file per snapshot by default. `cm1k_run --files N` writes N bands of rows:
  13.7-14.4 GB/s with one file, 17-19 GB/s with 2 to 8 (same test, other nodes).
- After an error, files are not closed while the exception unwinds: closing is
  collective and would hang the other ranks. `cm1k_run` then aborts the job.
- A device lambda must not be inside a generic lambda or a private member
  function (nvcc).

Contents and checks of the output files: [report 06](reports/06_io.md).

## Changes from the earlier cm1k

- The oracle is cm1-ucla (pinned submodule), not stock NCAR CM1.
- `Real` is `float` or `double` by build option (`CM1K_DOUBLE_PRECISION`);
  production is expected to run in `float`. Domain sums that the Fortran does in
  double use `SumReal`.
- Only what the brief's port table needs, in the brief's order. Out-of-scope
  schemes from the earlier branches (MYNN, MYJ, YSU, GFS-EDMF, GFDL, Thompson,
  terrain, open boundaries) are not brought in.
- Global sums: the Fortran's dry-mass sum (`apmasscon = 1`) depends on the MPI
  decomposition at round-off level in double precision. cm1k uses exact integer sums
  (`ExactSum`, `share/cm1k_comm.hpp`), so results do not depend on the decomposition
  or on the order of a GPU reduction. `oracle/exact_mass.patch` does the same in the Fortran.

## Testing

1. **Component tests:** the arguments of a Fortran routine are dumped from a full run.
   The port runs on the same input and must give the same bits as the dumped output
   (`morrison_check`, `rrtmg_check`, `cm1k_validate turb`). The replay programs in
   `oracle/replay` call the original routine on any such input, also on synthetic ones.
2. **Step tests:** `cm1k_validate stages` runs each part of a step from the Fortran's own
   input; `run` integrates from a dump, or from cm1k's own initial state with `--init`,
   and compares every prognostic array at the dumped steps.
3. **Statistical tests:** independent cm1k members against the spread of a Fortran seed
   ensemble (brief tests 3, 4, 6, 8; criterion in [PLAN.md](PLAN.md)).

Where tests run: Perlmutter for anything substantial (see `CONTRIBUTING.md`);
GitHub CI builds and runs the fast tests only.
