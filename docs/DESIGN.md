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
  No FMA contraction (`-ffp-contract=off`), no fast-math.
- **Options fail loudly.** An unported namelist value throws; it never silently
  runs something else.
- **Kernels are device-safe.** Use `Kokkos::` math, capture by value, no
  virtuals or host containers in kernels.

## State layout and plugging in a component

[STATE.md](STATE.md) is the contract: array bounds and staggering, species
order, time levels, the order of one step, which halo points are valid, the
`Process` hooks, and the rules for kernels. Read it before porting a component.

## Changes from the earlier cm1k

- The oracle is cm1-ucla (pinned submodule), not stock NCAR CM1.
- `Real` is `float` or `double` by build option (`CM1K_DOUBLE_PRECISION`);
  production is expected to run in `float`. Domain sums that the Fortran does in
  double use `SumReal`.
- Only what the brief's port table needs, in the brief's order. Out-of-scope
  schemes from the earlier branches (MYNN, MYJ, YSU, GFS-EDMF, GFDL, Thompson,
  terrain, open boundaries) are not brought in.
- Global sums: the dry-mass correction (`apmasscon = 1`) makes double-precision
  results depend on the MPI decomposition at round-off level (found 19 Dec
  2026). The port will use order-independent (for example fixed-order or
  compensated) sums so results do not depend on the decomposition or the GPU
  reduction order.

## Testing

1. **Component tests:** a `bind(C)` shim calls the Fortran routine on the same
   inputs as the C++ port; compare bit for bit, or to round-off with a comment
   saying why.
2. **Step tests:** start from a `cm1dump` reference at step 0, advance, and
   compare every prognostic array at the dumped steps.
3. **Statistical tests:** C++ run inside the spread of a Fortran seed ensemble
   (brief tests 3, 4, 6, 8).

Where tests run: Perlmutter for anything substantial (see `CONTRIBUTING.md`);
GitHub CI builds and runs the fast tests only.
