# Performance and code-review follow-up checklist

Reviewed: 2026-12-10, commit `1fd837232`; backlog updated: 2026-12-19.

Scope: package sources, both extensions, and relevant tests. `QUARRY`, `quarry/`,
and the untracked `papers/` were excluded. Completed issues have been removed;
their fixes remain recorded in `CHANGELOG.md` and the regression tests.
The focus below is performance planning, not implementation or a claim that every
supported configuration was tested. Line references in the remaining correctness
items refer to the original review.

Evidence labels:
- **Reproduced:** observed in small Julia examples.
- **Inspection:** follows from the source; needs a dedicated regression test.
- **Measured:** observed in the historical microbenchmarks below.
- **Profile:** a potential optimization; measure before changing behavior.

Priorities: **P1** = wrong results, ignored functionality, or serious robustness
risks; **P2** = narrower correctness/API/maintenance issues. Performance items have
their own section and are not all equally urgent.

## Performance bottlenecks and intended changes

Keep numerical behavior, callback indexing, and return-value ownership unchanged.
Measure setup and warmed repeated calls separately; validate residuals, Jacobians,
parameter derivatives, and solutions before comparing timings. Resolve relevant
open correctness contracts below rather than baking their defects into fast paths.

- [ ] **F01 — Cache local geometry/work buffers and AD preparations per state
  and partition.** **Measured / profile.**
  Implementation, documented workspace types, and benchmarks are in place.
  The Julia 1.14.0-rc1 full run after compatibility-key removal passed
  all 3,436 checks. The mutable-callback-wrapper follow-up passes 2,513
  regressions and the core documentation build, with lower warmed allocations
  in all six probes.
  `src/vfvm_assembly.jl` (`assemble_nodes`, `assemble_edges`, boundary variants);
  `src/vfvm_physics.jl` (`ResJacEvaluator`): before F01, every assembly recreated
  buffers, evaluators, local Jacobians, and ForwardDiff configurations, even for
  absent callbacks. Full-width chunks scaled with all species slots and parameters.
  The historical sparse-ID probe below was approximately 103× slower with
  `[1,64]` than `[1,2]`, despite identical active DOF counts.

  Intended changes:
  - Add state-owned, per-partition workspaces for geometry, local inputs/results,
    and callback-specific AD preparations; avoid preparing absent callbacks.
  - Initialize workspaces once per state; refresh time, embedding, parameters,
    and data on reuse without compatibility keys. Keep callbacks and system
    structure fixed; give `similar(state)` its own mutable workspaces.
  - Benchmark bounded AD chunks first; then investigate compact local derivative
    seeds while preserving public species IDs and callback-array indexing.

- [ ] **F02 — Avoid rectangular broadcasts for sparse solution arrays.**
  **Measured / inspection.**
  `src/vfvm_assembly.jl`, `src/vfvm_solver.jl`, `src/vfvm_sparsesolution.jl`:
  generic broadcasts traverse species × nodes and repeatedly search sparse
  columns, including inactive entries. Resetting the same 2,002 active DOFs
  becomes approximately 113× slower when the highest species ID rises from
  `2` to `256`.

  Intended changes:
  - Route internal resets, copies, and active-value arithmetic through `dofs`
    instead of rectangular indexing; require compatible layouts for direct copies.
  - Retain inactive-entry `NaN` reads and ignored writes at the public interface;
    benchmark fixed active DOF counts with increasingly sparse species IDs.

- [ ] **F03 — Add a residual-only assembly path, especially for explicit SciML
  solvers.** **Inspection / profile.**
  `src/vfvm_diffeq_interface.jl` (`eval_rhs!`, `_eval_res_jac!`);
  `src/vfvm_assembly.jl`: every uncached RHS call computes and assembles the full
  Jacobian, even when the ODE algorithm never requests it.

  Intended changes:
  - Share assembly traversal between residual-only and residual/Jacobian modes;
    use value evaluators and skip AD, matrix updates, and unrequested parameter
    derivatives in the residual-only mode, including generic operators.
  - Track residual and Jacobian validity separately under the existing
    `state_hash`/`invalidate_state!` contract; an RHS-only call must not mark the
    Jacobian valid. Keep prototype construction on the full assembly path.
  - Compare RHS-only, RHS-then-Jacobian, and explicit/implicit solve workloads;
    measure full-vector hashing separately without weakening invalidation.

- [ ] **F04 — Skip time-independent/redundant storage work.** **Inspection / profile.**
  `src/vfvm_assembly.jl` (`assemble_nodes`, `assemble_bnodes`): stationary
  assembly evaluates current storage, its Jacobian, and old storage, only to
  multiply by zero. Transient Newton iterations reevaluate unchanged old storage.

  Intended changes:
  - Bypass bulk/boundary storage evaluation and differentiation when
    `tstepinv == 0`; leave SciML mass-matrix and impedance storage assembly intact.
  - Cache old-state storage values and required parameter derivatives across
    Newton iterations at the same callback context; refresh for changed old
    solutions, time, embedding, parameters, or data, including retries.
  - Test stationary storage-domain failures and transient retry equivalence;
    do not assume storage is independent of time or user data.

- [ ] **F05 — Remove full-solution temporaries from each nonlinear/time step.**
  **Inspection / profile.**
  `src/vfvm_solver.jl` (`solve_step!`, solve entry points);
  `src/vfvm_solvercontrol.jl` (`delta`): `damp * dofs(update)` allocates before
  subtraction, and default `delta` materializes `u-v`. Solve calls allocate a
  fresh output despite a preallocated `state.solution`.

  Intended changes:
  - Fuse damped updates over DOFs and compute the default difference norm without
    constructing a solution-sized difference; preserve custom `delta` callbacks.
  - Reuse state-owned output/scratch arrays where ownership permits; keep returned
    solutions, stored snapshots, and caller inputs independent where promised.
  - Measure allocations per Newton iteration, accepted/rejected step, and repeated
    `solve!(state)`; test aliasing and callback behavior, not just numerical values.

- [ ] **F06 — Benchmark edgewise assembly as the preferred large-grid path.**
  **Inspection / profile.**
  `src/vfvm_system.jl` (assembly strategy), `src/vfvm_assembly.jl`:
  default cellwise assembly repeats node/flux callback and AD evaluations for
  neighboring cells, especially in 3D and for complex physics.

  Intended changes:
  - Compare cellwise/edgewise setup, memory, callback counts, repeated assembly,
    and total solve time on 1D–3D, multi-region, and partitioned problems.
  - Verify equivalent residuals/Jacobians and region-dependent callbacks before
    recommending edgewise assembly; change defaults only if compatibility and
    representative end-to-end gains justify it.

- [ ] **F07 — Reduce generic-operator and measurement differentiation overhead.**
  **Inspection / profile.**
  `src/vfvm_assembly.jl` (`_eval_and_assemble_generic_operator`) allocates a global
  result vector and merges the generic Jacobian through scalar sparse updates.
  `src/vfvm_impedance.jl` (`measurement_derivative`) sizes a scalar measurement
  output like the entire input vector and leaves unwritten outputs uninitialized.

  Intended changes:
  - Reuse zeroed generic-result buffers and cache a mapping into the assembled
    CSC values once the sparsity pattern is stable; rebuild it on pattern changes.
  - Use a correctly sized/initialized scalar measurement output, checking return
    shape compatibility; reuse differentiation preparation for repeated evaluations.
  - Benchmark scalar-gradient versus sparse-Jacobian approaches and verify
    derivatives against finite differences; keep mutable AD work state-private.

- [ ] **F08 — Measure threading, locking, and allocation-diagnostic overhead.**
  **Inspection / profile.**
  `src/vfvm_assembly.jl`, `src/vfvm_geometryitems.jl`, `src/vfvm_state.jl`:
  each color launches threaded loops, and each new geometry object acquires the
  grid-access lock. Allocation counters run even when warnings are disabled and
  exclude evaluator construction outside the measured loops.
  `similar(state)` also replaces a multithreaded matrix with a serial extendable
  matrix; clones and shared generic-operator preparations need a concurrency audit.

  Intended changes:
  - Measure whole-call allocations, lock/setup cost, and serial/threaded crossover
    points; make allocation diagnostics opt-in if their measured cost warrants it.
  - Reuse per-partition geometry from F01 and investigate serial fallback for
    small workloads; preserve coloring and separate edgewise node/edge loops.
  - Preserve partition-capable matrices in cloned states and isolate mutable
    preparations; test concurrent pattern growth and independent state solves.

- [ ] **F09 — Reuse impedance/test-function linear-solver setup.**
  **Inspection / profile.**
  `src/vfvm_impedance.jl` (`solve!`) performs a fresh sparse LU for every frequency
  despite a largely fixed sparsity pattern. `src/vfvm_testfunctions.jl`
  constructs a new linear problem for each test function despite storing a state.

  Intended changes:
  - Cache storage-to-system CSC index mappings and update frequency-dependent
    values directly; reuse symbolic factorization where the backend supports it,
    while refreshing numerical factors for every changed matrix.
  - Reuse test-function linear caches and factorizations when only the RHS
    changes; rebuild on operator, pattern, or solver-setting changes (see C18).
  - Benchmark frequency sweeps and multiple test functions, retaining
    nonsymmetric storage coverage and failed-solve checks.

- [ ] **F10 — Reduce repeated postprocessing sweeps and small-array allocations.**
  **Inspection / profile.**
  `src/vfvm_postprocess.jl`, `src/vfvm_testfunctions.jl`,
  `ext/VoronoiFVMExtendableFEMBaseExt.jl`, `src/vfvm_quantities.jl`:
  flux reconstruction creates temporaries per edge/species; transient
  test-function fluxes perform five grid sweeps; FEM traversal uses allocating
  vector expressions. Quantity `views` copies `U[ispec,:]` before taking a view.

  Intended changes:
  - Accumulate fluxes and FEM segment contributions in reusable buffers with
    in-place loops/broadcasts; reuse interpolation scratch arrays.
  - Fuse compatible test-function passes while preserving individual integral
    APIs and time/parameter context; resolve C23–C24 before comparing results.
  - Take quantity views directly from the parent array where supported, preserving
    sparse/dense aliasing contracts; benchmark whole postprocessing workloads.

### Suggested performance work order

1. Establish reproducible benchmarks: dense/sparse unknowns, sparse species IDs,
   parameters, cheap/expensive callbacks, and serial/partitioned 1D–3D grids.
   Record environment, first-call setup, warmed time/allocations, and solve time.
2. Remove avoidable vector passes/temporaries (F02, F05); cache workspaces before
   tuning AD chunk sizes or local species handling (F01).
3. Separate residual/Jacobian work and eliminate redundant storage work (F03–F04),
   preserving the state-cache invalidation contract.
4. Use measurements to choose assembly/threading policies (F06, F08); then target
   generic operators, impedance, and postprocessing where workloads justify it
   (F07, F09–F10).

### Historical baseline measurements — 2026-12-10

Julia `1.14.0-beta2`, 20 Julia threads; these probes used unpartitioned grids,
so assembly itself was serial. They have not been rerun for this backlog update.
Each number is the minimum of three measurements after two warm-up assemblies;
these are indicative microbenchmarks, not stable performance thresholds.
Assembly used an equidistant unit-interval grid, `assembly=:edgewise`, default
storage, `inival=1`, and `f[i]=u[i,1]-u[i,2]` for every species slot.
The measured call was `evaluate_residual_and_jacobian!(state,u)`.

| Nodes | Unknown storage | Enabled species | Active DOFs | Allocated bytes | Assembly time |
| ---: | --- | --- | ---: | ---: | ---: |
| 101 | dense | `[1,2]` | 202 | 9,632 | 0.124 ms |
| 1,001 | dense | `[1,2]` | 2,002 | 9,632 | 0.979 ms |
| 101 | sparse | `[1,2]` | 202 | 9,632 | 0.134 ms |
| 101 | sparse | `[1,64]` | 202 | 1,734,568 | 13.875 ms |

Separate sparse-array reset probe: 1,001 nodes, exactly two enabled species,
`u .= 0.0`, minimum of three batches of 50 resets, divided by 50:

| Enabled species | Active DOFs | Time per reset |
| --- | ---: | ---: |
| `[1,2]` | 2,002 | 3.72 µs |
| `[1,64]` | 2,002 | 116.11 µs |
| `[1,256]` | 2,002 | 420.77 µs |

### F01 old/new comparison — 2026-12-20

Old: commit `ac38d0312`, before F01. New: the current F01 worktree with one-time
state-private workspace setup and mutable callable wrappers.
Both were rerun with Julia `1.14.0-rc1`, byte-identical `Manifest-v1.14.toml` files,
and an Intel Core i7-13700H.
ForwardDiff is `1.5.1`, DiffResults `1.1.0`,
ExtendableSparse `2.5.1`, DifferentiationInterface `0.7.22`, and LinearSolve `5.21.3`.
Runs were sequential, with no concurrent validation jobs. Both used optimization
level 2 and CPU target `raptorlake`.

Workload: unit-interval grids, `assembly=:edgewise`, default storage, `inival=1`,
and `f[i]=u[i,1]-u[i,2]` for every species slot. The REPLs have 20 threads, but
these unpartitioned assemblies are serial. Each sample calls
`evaluate_residual_and_jacobian!` and performs a full assembly, not numerical-cache
reuse. Both versions are checked against the analytical diffusion matrix.
Times and allocated bytes are the minima of 30 samples after warm-up; these are
microbenchmarks, not end-to-end solve timings or performance guarantees.

| Nodes | Unknown storage | Species | Old time (ms) | New time (ms) | Speedup | Old bytes | New bytes |
| ---: | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 101 | dense | `[1,2]` | 0.1218 | 0.0328 | 3.71× | 9,728 | 864 |
| 101 | sparse | `[1,2]` | 0.1311 | 0.0396 | 3.31× | 9,728 | 864 |
| 101 | sparse | `[1,64]` | 13.6155 | 2.8651 | 4.75× | 1,734,664 | 11,504 |
| 1,001 | dense | `[1,2]` | 0.9915 | 0.2951 | 3.36× | 9,728 | 864 |
| 1,001 | sparse | `[1,2]` | 1.0833 | 0.3582 | 3.02× | 9,728 | 864 |
| 1,001 | sparse | `[1,64]` | 133.5743 | 28.4371 | 4.70× | 1,734,664 | 97,952 |

First assembly on a fresh state, with compilation already warmed: local
preparations and sparse-pattern growth are included; system/state construction
and JIT compilation are excluded. Again, minima of 30 samples:

| Nodes | Unknown storage | Species | Old time (ms) | New time (ms) | Old bytes | New bytes |
| ---: | --- | --- | ---: | ---: | ---: | ---: |
| 101 | dense | `[1,2]` | 0.1295 | 0.0589 | 77,104 | 77,120 |
| 101 | sparse | `[1,2]` | 0.1390 | 0.0654 | 77,104 | 77,120 |
| 101 | sparse | `[1,64]` | 13.6473 | 2.4523 | 1,802,040 | 236,864 |
| 1,001 | dense | `[1,2]` | 1.0637 | 0.3813 | 438,032 | 438,048 |
| 1,001 | sparse | `[1,2]` | 1.1440 | 0.4462 | 438,032 | 438,048 |
| 1,001 | sparse | `[1,64]` | 133.0494 | 24.4817 | 2,162,968 | 684,240 |

The warmed speedup is 3.02–4.75×, with allocated bytes down 91.1–99.3%.
Sparse species gaps remain expensive, and the wide-species case still allocates
in proportion to grid size; these results do not establish allocation-free assembly.
For `[1,2]`, first-assembly allocations are 16 bytes higher than before F01;
the large allocation reductions concern warmed repeated assembly.
Reproduce with `test/benchmark_f01.jl`, using the same script and dependency
manifest in separate old/new Julia sessions. The active manifest's SHA-256 is
`f6f7184387ea9c07302b34f34bb0d95fd1cb58e695d45b65b15f372530f48c72`.

## Remaining correctness and API work

### P1 — Numerical correctness and robustness

- [ ] **C14 — Repair system completion/mutation safety.**
  **Reproduced / inspection.** `src/vfvm_system.jl:396–409,460–481,523–545,565–630`:
  the late-species guard checks `isdefined(system,:matrix)`, although matrices
  now live in `SystemState`. Adding a boundary species after constructing a state
  succeeds, leaves `is_complete=true` and `species_homogeneous=true`, and leaves
  the existing state with the old array shape.
  Reject incompatible mutations or invalidate/rebuild affected metadata/states.
  Also move `update_grid!` inside `_complete!`'s `try/finally`: an exception
  there currently leaks the outer global lock. Recheck completion after acquiring
  the lock and publish `is_complete` before releasing it.

### P2 — API consistency, edge cases, and maintainability

- [ ] **C15 — Dispatch on the state's actual matrix representation.**
  **Reproduced / inspection.** `src/vfvm_solver.jl:45–51,270`;
  `src/vfvm_state.jl:123–154`; `src/vfvm_diffeq_interface.jl:57,127`:
  linear algorithm selection uses `system.matrixtype`, even when the state
  overrides it or resolves `:auto`. A sparse-configured system with a tridiagonal
  state fails during solve. Residual/SciML helpers also unconditionally call
  `flush!` and access `.cscmatrix`; `prepare_diffeq!` on a tridiagonal state
  throws `MethodError`. Test every advertised matrix format through solve,
  evaluation, and SciML entry points; either support or explicitly reject
  incompatible generic/nonlocal operators.

- [ ] **C17 — Clarify and honor mutation semantics of solver callbacks.**
  **Reproduced / inspection.** `src/vfvm_solver.jl:39,363–367,418–432,525–529`:
  `pre(solution,t)` runs before `solve_step!` overwrites `solution` from
  `oldsol`, so changes intended to seed the next nonlinear iterate disappear.
  A `pre` callback setting the solution to `10` still starts a unit-initial-value
  evolution from `1`. Snapshots are also copied before `post`, so post-callback
  mutations can affect continuation without appearing in output.
  Specify whether these callbacks may change solution values; preserve separate
  old-time storage if supporting initial-guess changes.

- [ ] **C18 — Reuse state parameters and refresh changed linear-solver settings.**
  **Reproduced / inspection.** `src/vfvm_solver.jl:600–630`;
  `src/vfvm_linsolve.jl:18–44`: `solve!(state)` defaults to an empty parameter
  vector rather than `state.params`; a parameterized state throws unless params
  are supplied again. Once a linear cache exists, changing the requested
  algorithm, tolerances, or iteration limit does not pass those settings through
  initialization again. Define and test supported changes between solves.

- [ ] **C19 — Handle singleton/empty transient histories explicitly.**
  **Reproduced / inspection.**
  `src/vfvm_transientsolution.jl:62,94–111`;
  `src/vfvm_postprocess.jl:443–450`: interpolation unconditionally reads
  `sol.t[2]`. `TransientSolution(0.0,ones(1,2))(0.0)` throws `BoundsError`.
  Bochner norms also assume two times. Define singleton behavior, validate
  nonempty, ordered, matching state/time sequences, and test out-of-range queries.

- [ ] **C20 — Repair broken convenience constructors.** **Reproduced / inspection.**
  `src/vfvm_physics.jl:271–286`: `Physics(physics,data)` references nonexistent
  `.generic` and `.generic_sparsity` fields and fails even on `Physics()`.
  `src/vfvm_densesolution.jl:45` still calls obsolete
  `Matrix{T}(nspec,nnodes)` without `undef`.
  Test the documented constructors and preservation of all callback fields.

- [ ] **C21 — Make general `Lp`/`W1p` routines genuine norms, or restrict their
  supported arguments.** **Reproduced.**
  `src/vfvm_postprocess.jl:344–348,386–398`: signed powers can produce negative
  values, cancellation, or fractional-power errors. A constant `-1` on the unit
  interval has `lpnorm(...,1) == -1`; a simple linear profile can also have
  `w1pseminorm(...,1) == -1`.
  Use appropriate absolute values, validate `p`, and specify complex-value and
  infinity-norm support. Preserve/document the existing sum-of-norms convention
  separately from this sign defect.

- [ ] **C22 — Index continuous-quantity integrals by species, not quantity ID.**
  **Reproduced.** `src/vfvm_quantities.jl:460–466`:
  `SolutionIntegral` stores species rows, but `I[q,region]` uses `q.id`.
  With `ContinuousQuantity(...;ispec=2,id=1)` and value `4`, this returns `0`
  instead of the species-2 integral `4`. Test explicit/reordered IDs and mixtures
  of continuous, discontinuous, and interface quantities.

- [ ] **C23 — Forward data and simulation context through postprocessing.**
  **Reproduced / inspection.** `src/vfvm_postprocess.jl:287–292` drops the
  `data` keyword in the `nodeflux(system,U)` overload; a data override of `3`
  gives the same reconstruction as default data `1`.
  `edgeintegrate` allocates a parameter tail but never initializes it
  (`158–173`), while `nodeflux` omits it (`230–246`).
  Node/edge integrals and transient test-function integrals also construct
  geometry at fixed times rather than each snapshot's time
  (`src/vfvm_testfunctions.jl:190,258,306,348,405`).
  Add consistent `time`/embedding/parameter forwarding and test time-dependent
  physics against direct callback evaluation.

- [ ] **C24 — Resolve the extra time-step division in transient test-function
  integration.** **Inspection.** `src/vfvm_testfunctions.jl:189–190,222–227`:
  the single-step routine already computes a flux/rate, including the storage
  difference divided by `Δt`; the transient wrapper divides the entire result
  by `Δt` again with default `rate=true`.
  Establish the intended rate-versus-integrated-amount API and test agreement
  between the single-step and transient interfaces for nonunit/nonuniform steps.
  The docstring currently acknowledges the behavior but does not resolve its
  physical meaning.

- [ ] **C25 — Restore bounds checks at public callback-array interfaces.**
  **Reproduced / inspection.** `src/vfvm_geometryitems.jl:38,48–49,67,92,102`:
  unconditional `@inbounds` bypasses checks even for user callback indexing.
  For a one-species edge view of `[3,7]`, invalid access `u[2,1]` returns the
  other endpoint's value `7`. Other out-of-range reads/writes can access memory
  outside the buffer. Add `@boundscheck` validation, retaining an opt-in fast
  internal path, and test invalid species, endpoint, coordinate, and parameter
  indices without performing unsafe out-of-bounds writes.
  Correct the existing one-species norm test's `u[2,1]` access
  (`test/test120_norms.jl:35`), which currently relies on this unchecked layout.

- [ ] **C26 — Repair the one-dimensional velocity/divergence path.**
  **Reproduced / inspection.** `src/vfvm_formfactors.jl:519–524,584–590`:
  `bfacevelocities` invokes a one-argument callback, unlike `edgevelocities`'s
  two-argument convention; it also fills a two-row result with linear indexing
  rather than `[1,ibface]`. `calc_divergences` assumes two nodes per boundary face
  and throws on a 1D grid. Test a constant velocity's boundary values and zero
  discrete divergence in 1D, not only the 2D FEM example.

- [ ] **C27 — Fix disk-vector element typing and make resource ownership safe.**
  **Reproduced / inspection.** `src/vfvm_transientsolution.jl:124,130–138,183–194`:
  `VectorOfDiskArrays{T}` advertises the scalar element type of a stored matrix,
  although indexing returns a matrix. `copy(v)` consequently fails trying to
  convert a matrix to `Float64`.
  Parameterize by the stored object's type and test standard vector operations.
  Increment `n` only after a successful write. Review opening existing
  caller-supplied filenames with `"a+"` and deleting them in the finalizer;
  distinguish owned temporary files and provide deterministic close/cleanup.

- [ ] **C28 — Handle empty and linear solver histories.** **Reproduced / inspection.**
  `src/vfvm_solver.jl:132–135`; `src/vfvm_history.jl:56–67,133–146`:
  linear solves break before adding convergence entries, so
  `history_summary` fails even with `log=true`. A one-step transient summary
  also fails because discarding the first entry leaves an empty collection.
  Supply meaningful empty/single-step/linear summaries; check that
  `nlin` represents the intended total rather than only the last linear solve.

- [ ] **C29 — Validate controls and fail clearly on unsupported inputs.**
  **Inspection.** `src/vfvm_solver.jl:113,399–417,493–494,611–624`;
  `src/vfvm_solvercontrol.jl:145–205`:
  reject zero factorization intervals, invalid step bounds/growth/reduction
  factors, and unordered/empty target sequences. A reduction factor of `1`
  can retry a persistently failing step forever.
  Invalid initial arrays currently only emit `@error`.
  Preserve original exceptions/backtraces on rethrow and always
  propagate interrupts rather than wrapping them as `ErrorException`.

- [ ] **C30 — Bound the FEM segment traversal and restore grid state on errors.**
  **Inspection.** `ext/VoronoiFVMExtendableFEMBaseExt.jl:80–105,163–319`:
  the outer `while true` has no traversal/progress guard, and a failed cell lookup
  can set `icell=0` and continue. Add explicit handling for leaving the mesh,
  cycling, and lack of progress.
  `prepare_segment_integration` changes the caller's coordinate system;
  capture and restore it with `try/finally`, including failure paths.
  Test degenerate segments, mesh boundaries, and axisymmetric cases.

- [ ] **C31 — Correct misleading array/numeric documentation and contracts.**
  **Reproduced / inspection.** `src/vfvm_postprocess.jl:296–326` says Julia's
  `norm(matrix,2)` is a spectral norm, but it is the entrywise Euclidean norm:
  `norm([1 0;0 1],2) == sqrt(2)`, not `1`.
  `src/vfvm_geometryitems.jl:61–67` makes `DParameters <: AbstractVector` report
  a two-dimensional size `(n,1)`. Audit its collection/broadcast behavior and
  settle the vector contract.
  Also make the constant-mass SciML limitation prominent at `ODEProblem`:
  `storage=u^2` currently produces a zero mass matrix by differentiation at zero.
  Consider rejecting unsupported nonlinear storage rather than silently
  representing a different equation.
