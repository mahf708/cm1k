# State, fields and how a component plugs in

The contract between the dynamical core and everything else (microphysics,
turbulence, surface, radiation, I/O). Stable since 19 Dec 2026: additions are
fine, changes to what is here get a worklog entry. The code is in
`src/cm1k/share/cm1k_state.hpp`, `share/cm1k_config.hpp`,
`driver/cm1k_process.hpp` and `driver/cm1k_model.hpp`.

## Arrays

All arrays are `FArray<Rank>` of `Real` with the Fortran's bounds, i fastest.
For a rank that owns `ni x nj x nk` points: `ib = -2`, `ie = ni+3`, `jb = -2`,
`je = nj+3` (three halo points) and `kb = 0`, `ke = nk+1` (one ghost level).

| Stagger | Example | Bounds | Owned points |
|---|---|---|---|
| C (cell centre) | `tha` | `ib:ie, jb:je, kb:ke` | `1:ni, 1:nj, 1:nk` |
| U (west face) | `ua` | `ib:ie+1, jb:je, kb:ke` | `1:ni+1, 1:nj, 1:nk` |
| V (south face) | `va` | `ib:ie, jb:je+1, kb:ke` | `1:ni, 1:nj+1, 1:nk` |
| W (lower face) | `wa`, `tkea` | `ib:ie, jb:je, kb:ke+1` | `1:ni, 1:nj, 1:nk+1` |

Water species are the last index of one 4-d array, `q(i,j,k,n)`,
`n = 1..numq`. These arrays may pass 2^31 elements: index them with `q(i,j,k,n)`
or take one species, never `Kokkos::subview` or `q.view()(...)` (Kokkos indexes
GPU views with 32 bits; see report 03). `Config` holds `nqv`, `nqc`, the liquid range `nql1:nql2`, the
ice range `nqs1:nqs2` and the names. `species(q, n)` gives one species as an
`FArray3`; it shares the data and must not outlive `q`.

| `ptype` | Species, in order |
|---|---|
| 0 | qv |
| 1 (Kessler) | qv qc qr |
| 5 (Morrison) | qv qc qr qi qs qg nci ncs ncr ncg |

There is no terrain, so grid metrics and base state are **columns**
(`FArray1`): the Fortran's `th0(i,j,k)` is `th0(k)`. `dx` and `dy` are uniform
(`uh = vh = uf = vf = 1`, also written `ruh`, `rvh`, ... in the Fortran: drop
them).

## Prognostic fields

| Field | Meaning | Units |
|---|---|---|
| `ua va wa` / `u3d v3d w3d` | velocity | m/s |
| `tha` / `th3d` | potential temperature minus `th0` | K |
| `ppi` / `pp3d` | Exner function minus `pi0` | 1 |
| `qa` / `q3d` | mixing ratios; number per kg of dry air | kg/kg; 1/kg |
| `tkea` / `tke3d` | sub-grid TKE (only if `sgsmodel = 1`) | m2/s2 |
| `rho`, `prs` | **dry-air** density, pressure | kg/m3, Pa |
| `rr`, `rf` | 1/`rho`; `rho` at w levels | |
| `ppx` | `pp3d` plus divergence damping | 1 |
| `qpten qtten qvten qcten` | microphysics tendencies of the last step (`ptype >= 1`) | per s |

The "a" arrays are time level n. The "3d" arrays are being advanced; after the
last RK stage they are at n+1.

## One time step (`Model::step`)

| # | Call | Fortran | What physics may do |
|---|---|---|---|
| 1 | `Dyncore::begin_tendencies` | solve1 | |
| 2 | `Process::add_tendencies` | solve1 | read "a" arrays; **add to** `ten().uten1 vten1 wten1 thten1 qten tketen` |
| 3 | `Dyncore::end_tendencies` | solve1 | (`ppten` from the tendencies, plus last step's microphysics) |
| 4 | `Dyncore::advance` | solve2 | |
| 5 | `Process::adjust` | microphysics in solve2/mp_driver | update `th3d q3d pp3d rho prs` in place on **owned points** |
| 6 | `Dyncore::finish` | solve3 | (halos, "3d" to "a", `rr`, `rf`, the next `qpten` etc.) |
| 7 | `Process::diagnose` | sfc_and_turb, radiation, diagnostics | read "a" arrays at n+1; store own fields for the next step |

Microphysics: at step 5 the previous step's `qpten qtten qvten qcten` have been
taken out again, and those arrays hold the values before microphysics.
`finish()` forms the new tendencies from the difference, so a scheme only
updates `th3d q3d pp3d rho prs` and never touches them.

Do not write `u3d v3d w3d tke3d` in step 5: their halo messages are in flight.
They may be read on owned points (Morrison reads `w3d`).

## Which halo points are valid

In steps 2 and 7 ("a" arrays). "Faces" means the halo without its corners.

| Field | Valid beyond the owned points |
|---|---|
| `ua`, `va`, `wa` | one layer, faces (and `0`, `ni+2` / `nj+2` along the stagger) |
| `tha ppi qa tkea` | one layer, faces |
| `rho rr rf` | one layer, with corners |
| `ppx` | one layer, faces |
| `prs` | none |

The dynamics does not fill ghost levels `k = 0` and `nk+1` of cell-centred
fields. In step 5 no halo point is valid. A component that needs more points owns a
`HaloExchange` for them (below) and does not rely on leftovers.

Faces on a rank boundary (`u` at `ni+1`, `v` at `nj+1`) exist on both ranks and
are never exchanged: compute tendencies there on both, from the same inputs.

## Surface layer and sub-grid turbulence

`Surface` (bbc = 3) and `Sgs` (sgsmodel = 1) run in step 7, in this order, and
`Sgs` adds its tendencies in the next step 2. Registered fields, Fortran names:

| Field | Meaning | Valid halo |
|---|---|---|
| `kmh kmv khh khv` | eddy viscosity and diffusivity at w levels, m2/s | `km`: one layer with corners; `kh`: faces |
| `t11 t12 t13 t22 t23 t33` | sub-grid stresses, kg/m/s2 | as the velocity tendencies need |
| `tkesrc` | buoyancy, dissipation and shear terms of the TKE equation | none |
| `ust znt u1 v1 s1` (2-d) | friction velocity, roughness, lowest wind | one layer with corners |
| `tsk thflux qvflux hpbl psfc qsfc ...` (2-d) | surface state and fluxes | none |

With `tconfig = 1`, `kmv` and `khv` are the same arrays as `kmh` and `khh`.
A Fortran state dump is written **before** `sfc_and_turb` of that step, so its
surface fields and K are one step old; cm1k's own dumps are written after it and
say so (`#after_diagnose` in `index.txt`). `Surface::initialize` runs the scheme
once for the first kind and not for the second.

## Adding a component

1. Derive from `Process`. `role()` is `"microphysics"`, `"sgs"`, `"surface"` or
   `"radiation"`; `Model` refuses to step if the namelist asks for a role that
   nobody fills.
2. Allocate own fields in `initialize(Model&)` and register those that are
   output, restarted or tested: `model.fields().add("kmh", kmh, Stagger::W)`.
   2-d (surface) fields are `FArray2`. Use the Fortran name; a name can be
   registered once.
3. Read options in `Config::from_namelist` (or an own struct built from the
   `Namelist`) and **throw** on every value that is not ported.
4. Put sources in their own directory, e.g. `src/cm1k/microphysics/`, and tests
   in `tests/microphysics/` with a `CMakeLists.txt`. Both are found by glob: no
   shared file needs editing.

Halo exchange: build the plan once, use it every step. One plan carries any
number of fields in one message per neighbour.

```cpp
HaloExchange h("km", decomp, {HaloField{kmh, Stagger::W, 1, kAll, 1, nk + 1}});
h.start();  /* ... work that does not need the halo ... */  h.end();
```

Global sums: use `ExactSum` (0 <= term < 128). The result does not depend on the
number of ranks, the loop order or the device. Plain `parallel_reduce` sums of
floating-point numbers do, and must not feed back on the solution.

## Kernel rules

- Loops: `Kokkos::parallel_for("name", box3(i1, i2, j1, j2, k1, k2), KOKKOS_LAMBDA(int i, int j, int k) {...})`
  with inclusive bounds; `box2` over columns with a serial k loop inside for
  vertical recurrences. Column work arrays belong in a per-column scratch
  struct or a preallocated field, not in a heap allocation inside the kernel.
- Copy members to locals before the lambda (`const auto tha = m_s.tha;`). nvcc
  does not allow device lambdas in private or protected member functions.
- Literals: write `0.5_r`. The suffix converts the decimal text directly to the
  working precision, as gfortran does; `0.5` makes the expression double.
- Keep the Fortran's operation order and parentheses, and its precision: a
  `double precision` local stays `double` in single-precision builds. `x**2` is
  `x*x`. `a**b` with real b is `pow_pos(a, b)` from `share/cm1k_math.hpp` if a is
  always positive. It and `libm::exp`, `libm::log`, `libm::pow`
  (`share/cm1k_libm.hpp`) give glibc's single-precision bits on the GPU too;
  `Kokkos::exp` and `Kokkos::log` do not.
- FMA contraction is off on the host and the device (`CM1K_DEVICE_FMA` turns it
  on). Measured on an A100: it would make the dynamics less than 1% faster.

## Initial state, driver and restart

`initialize_case(model, InitConfig::from_namelist(nl, cfg))` (`src/cm1k/init/`)
fills the grid, base state, forcing and all "a" arrays, including the initial
`tkea`, then calls `Model::start`. `src/app/cm1k_run.cpp` is the time loop: a new
`Process` goes into `Model::add_default_processes` and needs no change there.

`Model::write_dump` and `load_dump` save and restore the dynamics, TKE and
the microphysics tendencies. A process with its own memory writes it in
`write_restart` and reads it back in `initialize` from `model.restart_dump()`
(null for a cold start). The surface layer does; **accumulated rain is not in the
dump yet**. A dump from several ranks can only be
read on the same decomposition.

## Testing against the Fortran

`cm1k_validate` (in `tests/validation/`) reads `cm1dump` directories:
`stages N...` checks each part of a step from the Fortran's own input, `turb
N...` only the surface layer and turbulence, `run N...` integrates from step 0
(`--from M`: from the dump of step M), `init` compares cm1k's own initial state (`--init`
starts `run` from it), `halos N...` compares halo points with a dump of the same
decomposition, `time N` measures speed, and `--tile X Y` repeats
a small case over a larger domain. It prints a state checksum that is equal if
and only if (for practical purposes) all bits are equal, on any number of ranks.

The stage dumps come from an oracle build with `CM1_DUMP_STAGES`
(`W/dyncore/oracle`, branch `stage-dumps`): `step_N.s1` after solve1, `.s2` after
solve2, `.mp` after the microphysics. A microphysics port can test itself on
`.s2` (input) and `.mp` (output).
The cases are in `W/runs/stage_dump`, with `W = /pscratch/sd/m/mahf708/cm1port`.
