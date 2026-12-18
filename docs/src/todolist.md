# Code-review follow-up checklist

Reviewed: 2026-12-10, commit `1fd837232`.

Scope: package sources, both extensions, and relevant tests. No implementation
changes were made. `QUARRY`, `quarry/`, and the untracked `papers/` were excluded.
This is a review backlog, not a claim that every supported configuration was tested.

Evidence labels:
- **Reproduced:** observed in small Julia examples.
- **Inspection:** follows from the source; needs a dedicated regression test.
- **Profile:** a potential optimization; measure before changing behavior.

Priorities: **P1** = wrong results, ignored functionality, or serious robustness
risks; **P2** = narrower correctness/API/maintenance issues. Performance items have
their own section and are not all equally urgent.

## P1 — Numerical correctness and robustness

- [x] **C01 — Correct the edge-reaction Jacobian signs.** **Solved.**
  `src/vfvm_assembly.jl:191–213`: the residual adds the edge reaction with the
  same sign at both endpoints, but two Jacobian blocks have negative signs.
  On one unit-length edge, `f[1] = u[1,1] + 2u[1,2]` gives the assembled matrix
  `[1 -2; -1 2]`, whereas finite differences give `[1 2; 1 2]`.
  Correct the blocks and test nonsymmetric endpoint/species couplings under both
  assembly strategies.
  Fixed 2026-12-10; regression test: `test/test_todolist.jl`, `test_c01`.

- [x] **C02 — Preserve the parameter tail when copying old boundary unknowns.**
  **Solved.** `src/vfvm_assembly.jl:388–395`: `UKOld .= UOld[:, bnode.index]`
  copies into the entire unknown-plus-parameter buffer, unlike the bulk path.
  Two species plus one parameter throw `DimensionMismatch`; one species silently
  broadcasts its old value over the parameter. With `bstorage = p*u`, `U=UOld=1`,
  `p=2`, and `tstep=1`, the storage residual is `[1 1]` instead of zero.
  Copy only `UKOld[1:nspecies]` and test both layouts.
  Fixed 2026-12-11; regression test: `test/test_todolist.jl`, `test_c02`.

- [x] **C03 — Make parameter derivatives agree with the assembled residual.**
  **Solved.** `src/vfvm_assembly.jl:108–111,280–287,413–415`:
  storage derivatives include `∂S(U,p)/∂p` but omit
  `-∂S(UOld,p)/∂p`. For bulk storage `S=p*u` on one unit edge, `U=3`,
  `UOld=2`, and `tstep=1`, each endpoint derivative is `1.5` rather than `0.5`.
  Separately, the second-endpoint outflow parameter contribution uses `+=`,
  while that endpoint's residual uses a minus sign. Add finite-difference checks
  of `state.dudp` for bulk/boundary storage and both outflow orientations.
  Fixed 2026-12-11; regression tests: `test/test_todolist.jl`,
  `test_c03_storage` and `test_c03_outflow`.

- [x] **C04 — Clip the first step of every target interval.** **Solved.**
  `src/vfvm_solver.jl:399–417,531–558`: clipping occurs only after an accepted
  step, not before entering a new interval. With `times=[0,0.05]`, default
  `Δt=0.1`, and a permissive update bound, the returned times are `[0,0.1]`.
  Enforce the interval endpoint and maximum step before every attempt, including
  fixed-step and embedding cases; test short and nonuniform intervals.
  Fixed 2026-12-11; regression test: `test/test_todolist.jl`, `test_c04`.

- [x] **C05 — Store and sample the accepted time, not the preceding time.**
  **Solved.** `src/vfvm_solver.jl:408,565–569`: `λ0` is the start of the
  last attempted step, but is used to label the final solution and invoke
  `sample`. For reaction `r=u`, `inival=1`, two steps of `0.1`, and
  `store_all=false`, the solution at `0.2` is stored at `0.1`; `sample` also
  receives `0.1`. Test solution/time pairing and callback times with either
  `store_all` setting.
  Fixed 2026-12-11; regression test: `test/test_todolist.jl`, `test_c05`.

- [x] **C06 — Never return a rejected iterate as accepted partial output.**
  **Solved.** `src/vfvm_solver.jl:429–503,560–569`: after a rejected or
  failed final attempt, `solution` can contain an unaccepted iterate.
  `store_all=false` still appends it, and `sample` is still called.
  For `r=u`, `inival=1`, `times=[0,0.1]`, `Δt=Δt_min=0.1`,
  `Δu_opt=0.001`, and `handle_exceptions=true`, output has duplicate times
  `[0,0]` and states `1` and `0.90909`, despite accepting no step.
  Return the last accepted state/time and define sampling behavior on failure.
  Fixed 2026-12-11; regression test: `test/test_todolist.jl`, `test_c06`.
  Sampling is restricted to completed target intervals.

- [x] **C07 — Evaluate impedance storage at the steady state with the correct
  geometry.** **Solved.** `src/vfvm_impedance.jl:112–114,126–147`:
  bulk storage is differentiated using an uninitialized `UK`, never filled from
  `U0`. For `S=(u-3)^2`, `U0=3`, the correct storage Jacobian is zero; a small
  run produced diagonal entries `-3`. The boundary evaluator is also constructed
  with `node`, not `bnode`: a callback requiring a boundary node fails, and
  boundary-region-dependent storage sees the wrong geometry.
  Initialize both evaluators' inputs from `U0`, include parameter values where
  required, and test nonlinear and region-dependent storage.
  Fixed 2026-12-11; regression test: `test/test_todolist.jl`, `test_c07`.

- [x] **C08 — Do not transpose the impedance storage contribution.**
  **Solved.** `src/vfvm_impedance.jl:236–244`: CSC column `i`, row
  `rowval[k]` is inserted at `(i,j)` instead of `(j,i)`.
  For storage Jacobian `[1 2; 3 4]`, the imaginary block becomes its transpose
  times the node volume. Test the assembled matrix and harmonic solution with
  nonsymmetric cross-species storage, including repeated frequencies.
  Fixed 2026-12-11; regression test: `test/test_todolist.jl`, `test_c08`.

- [x] **C09 — Check the linear solver's return code.** **Solved.**
  `src/vfvm_linsolve.jl:55–61`: any nonthrowing result is copied into the Newton
  update, even if the solver reports failure. A three-node linear problem with
  `KrylovJL_GMRES`, `maxiters_linear=1`, and a tight tolerance returned a
  non-solution as successful while LinearSolve reported `ReturnCode.MaxIters`.
  Check success before accepting `sol.u`; test nonconvergence and ensure that
  `is_linear=true` cannot bypass the failure.
  Fixed 2026-12-11; regression test: `test/test_todolist.jl`, `test_c09`.
  Unspecified (`Default`) statuses remain compatible with direct solvers.
  The mixture example uses fully coupled direct preconditioning for BiCGStab
  and a larger linear iteration budget instead of accepting failed iterations.

- [x] **C10 — Pass SciML callbacks as a keyword.** **Solved.**
  `src/vfvm_diffeq_interface.jl:186–193`: the fifth positional argument of
  `SciMLBase.ODEProblem` is `problem_type`, not `callback`.
  Passing a `DiscreteCallback` produces a problem with that callback as
  `problem_type`, and no `callback` entry in `prob.kwargs`.
  Use the supported keyword constructor and test that a callback actually fires.
  Fixed 2026-12-18; regression test: `test/test_todolist.jl`, `test_c10`.

- [x] **C11 — Honor state-specific data in SciML assembly and the mass matrix.**
  **Solved.** `src/vfvm_diffeq_interface.jl:22,76–84`:
  both paths use `system.physics.data`, ignoring `state.data`.
  With system data `1`, state data `3`, and `r=data*u`, the RHS at `u=1`
  remains `[-0.5,-0.5]` rather than `[-1.5,-1.5]` on a unit edge.
  The analogous storage callback also produces the wrong mass matrix.
  Test independent states with different data on the same system.
  Fixed 2026-12-18; regression test: `test/test_todolist.jl`, `test_c11`.

- [x] **C12 — Invalidate the SciML assembly cache when inputs other than `u,t`
  change.** **Solved.**
  `src/vfvm_diffeq_interface.jl:13–25,123–127,190`:
  `hash((u,value(t)))` excludes parameters, mutable data, boundary conditions,
  and grid/physics revisions. Changing a reaction parameter from `1` to `3`
  at unchanged `u,t` leaves the RHS unchanged.
  Built-in solves/evaluations can also overwrite the state's work arrays without
  clearing `uhash`, and preparation does not force invalidation.
  Introduce an explicit invalidation/versioning contract and test parameter
  callbacks, repeated problems, and mixed use of a state.
  Fixed 2026-12-18; regression test: `test/test_todolist.jl`, `test_c12`.
  Parameters, boundary arrays, data replacement, physics replacement, and grid
  rebuilds are tracked. Use `invalidate_diffeq!` for in-place user-data or
  captured-value changes; rebuild SciML problems after mass/sparsity changes.

- [x] **C13 — Stop silently ignoring documented physics keywords.**
  **Solved.** `src/vfvm_system.jl:209–214,320–340`;
  `src/vfvm_physics.jl:230–245`: `System` documents `generic_operator` and
  `generic_operator_sparsity`, but `Physics` accepts only `generic` and
  `generic_sparsity`; its catch-all kwargs discard the documented names.
  `System(...; generic_operator=...)` therefore has no generic operator.
  Add compatible aliases and diagnostics for unknown keywords; test misspelled
  callbacks and solve/control options as well.
  Fixed 2026-12-18; regression test: `test/test_todolist.jl`, `test_c13`.
  Canonical and legacy generic-operator names work; conflicting aliases error,
  while unknown physics/solve keywords warn for compatibility.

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

## P2 — API consistency, edge cases, and maintainability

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

- [x] **C16 — Make initialization use the right time/parameters and store the
  initialized state.** **Solved.**
  `src/vfvm_solver.jl:252–255,347–357`: the evaluation helper does not forward
  `t`, `embed`, or `params` to Dirichlet initialization.
  A boundary value equal to time is initialized to zero even with `t=2`.
  Transient construction saves the initial snapshot before applying Dirichlet
  conditions, and `oldsolution` remains the earlier copy.
  In transient mode the first time is also passed as the embedding parameter.
  Define handling of inconsistent initial data and test nonzero initial times,
  time/parameter-dependent boundaries, and stored initial snapshots.
  Fixed 2026-12-11; regression test: `test/test_todolist.jl`, `test_c16`.
  Initial Dirichlet/inactive values are initialized on a copy before storing
  the initial snapshot and old-time state; caller-owned initial data are unchanged.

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
  Invalid initial arrays currently only emit `@error`, and unknown solve kwargs
  are ignored. Preserve original exceptions/backtraces on rethrow and always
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

## Performance bottlenecks and profiling tasks

- [ ] **F01 — Cache local geometry/work buffers and AD preparations per state
  and partition.** **Measured / profile.**
  `src/vfvm_assembly.jl:48–65,131–140,315–328,432–439`;
  `src/vfvm_physics.jl:468–486`: every assembly recreates buffers, evaluators,
  local Jacobians, and ForwardDiff configurations, even for absent callbacks.
  Full-width chunks scale with all species slots and parameters, not just locally
  active species. The sparse-ID probe below is approximately 103× slower with
  `[1,64]` than `[1,2]`, despite identical active DOF counts.
  Benchmark cached preparations, bounded chunk sizes, and local active-species
  compression. Keep caches private to each concurrently used state/partition.

- [ ] **F02 — Avoid rectangular broadcasts for sparse solution arrays.**
  **Measured / inspection.**
  `src/vfvm_assembly.jl:522–527`; `src/vfvm_solver.jl:39,529`;
  `src/vfvm_sparsesolution.jl:120–128,177–203`:
  generic broadcasts traverse species × nodes and repeatedly search sparse
  columns, including inactive entries. Resetting the same 2,002 active DOFs
  becomes approximately 113× slower when the highest species ID rises from
  `2` to `256`. Use the DOF/nonzero vectors for operations whose semantics only
  concern active values; preserve the inactive-entry sentinel behavior.

- [ ] **F03 — Add a residual-only assembly path, especially for explicit SciML
  solvers.** **Inspection / profile.**
  `src/vfvm_diffeq_interface.jl:13–43`; `src/vfvm_assembly.jl:62–85,138–151`:
  every uncached RHS call computes and assembles the full Jacobian, even when the
  ODE algorithm never requests it. Separate residual validity from Jacobian
  validity, and test numerical equality before comparing explicit/implicit
  workloads. Account for the extra full-vector hashing pass as well.

- [ ] **F04 — Skip time-independent/redundant storage work.** **Inspection / profile.**
  `src/vfvm_assembly.jl:64–85,388–417`: stationary assembly still evaluates
  current storage, its Jacobian, and old storage, only to multiply by zero.
  Transient Newton iterations repeatedly evaluate unchanged old-time storage.
  Skip unnecessary stationary work and investigate caching old storage per
  attempted step, with invalidation for changing time, parameters, and data.
  This also avoids irrelevant storage-domain failures during stationary solves.

- [ ] **F05 — Remove full-solution temporaries from each nonlinear/time step.**
  **Inspection / profile.**
  `src/vfvm_solver.jl:130,347–348,656`;
  `src/vfvm_solvercontrol.jl:289`:
  `damp * dofs(update)` allocates before subtraction, and default `delta`
  materializes `u-v`. Solve calls allocate a fresh output despite a preallocated
  `state.solution`. Benchmark fused DOF updates, direct difference norms, and
  reusable output/scratch arrays while preserving return-value ownership.

- [ ] **F06 — Benchmark edgewise assembly as the preferred large-grid path.**
  **Inspection / profile.** `src/vfvm_system.jl:177–185,233`:
  default cellwise assembly repeats node/flux callback and AD evaluations for
  neighboring cells; this is especially expensive in 3D and for complex physics.
  Compare strategies on equivalent multi-region/partitioned problems before
  changing defaults; report setup cost separately from repeated assembly.

- [ ] **F07 — Reduce generic-operator and measurement differentiation overhead.**
  **Inspection / profile.** `src/vfvm_assembly.jl:654–675` allocates a new
  global result vector and merges the generic Jacobian through scalar sparse
  updates every evaluation.
  `src/vfvm_impedance.jl:264–277` sizes a nominally scalar measurement output
  like the entire input vector and leaves unwritten outputs uninitialized.
  Use correctly sized/initialized outputs, reusable buffers, and cached
  differentiation preparation; benchmark gradient-oriented approaches for large
  scalar measurements.

- [ ] **F08 — Measure threading, locking, and allocation-diagnostic overhead.**
  **Inspection / profile.**
  `src/vfvm_assembly.jl:534–603`; `src/vfvm_geometryitems.jl:194–215,379–402,556–592`:
  each color launches threaded loops, and each new geometry object acquires the
  grid-access lock. Allocation counters run even when warnings are disabled and
  exclude evaluator construction outside the measured loops.
  Measure whole-call allocations and serial/threaded crossover points; consider
  an opt-in diagnostic mode and preinitialized per-partition geometry.
  Audit `similar(state)` on partitioned systems too:
  `src/vfvm_state.jl:192–197` replaces a multithreaded matrix with a serial
  extendable matrix. Test concurrent pattern growth and generic-operator
  preparations shared between states before assuming clones are thread-safe.

- [ ] **F09 — Reuse impedance/test-function linear-solver setup.**
  **Inspection / profile.** `src/vfvm_impedance.jl:225–248` performs a fresh
  sparse LU for every frequency despite a largely fixed sparsity pattern.
  `src/vfvm_testfunctions.jl:109–124` constructs a new linear problem for each
  test function despite storing a reusable state.
  Benchmark symbolic-factorization/cache reuse and direct CSC value updates.
  Address C07–C09 before comparing optimized numerical results.

- [ ] **F10 — Reduce repeated postprocessing sweeps and small-array allocations.**
  **Inspection / profile.**
  `src/vfvm_postprocess.jl:248–264,347–348,397–398`;
  `src/vfvm_testfunctions.jl:222–227`;
  `ext/VoronoiFVMExtendableFEMBaseExt.jl:270–304`:
  flux reconstruction creates vector-expression temporaries per edge/species;
  test-function transient fluxes perform five separate grid sweeps;
  FEM traversal uses allocating `result += summand` and
  `bpint = bp1 + t*(bp2-bp1)`.
  Profile representative postprocessing workloads, fuse compatible passes, and
  update existing buffers in place. Quantity `views` also slices
  `U[ispec,:]` before taking a view (`src/vfvm_quantities.jl:224,244,256`),
  copying an entire species row; verify aliasing semantics before fixing it.

## Validation and benchmark notes

- Julia `1.14.0-beta2`, 20 Julia threads; the measurements below used
  unpartitioned grids, so assembly itself was serial.
- Existing `test/test060_state.jl`, `test/test090_transientsol.jl`, and
  `test/test110_diffeq.jl`: **97 assertions passed** through Kaimon.
  The complete package/example/notebook suite was not run.
- Small targeted probes reproduced the issues marked above; these probes were
  not added to the package tests because this task only creates a fixing backlog.
- Important existing coverage gap: `test/test110_diffeq.jl:27–41` constructs
  expected mass-matrix entries `d` but never asserts that `mass_matrix(state)`
  matches them. Extend this test rather than relying solely on Jacobian sign
  consistency.

### Small warmed allocation/timing probes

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

## Suggested fixing order

1. **Solved.** Numerical assembly, storage, and failed-solve acceptance: C01–C03, C07–C09.
2. **Solved.** Transient output/step correctness: C04–C06, C16.
3. **Solved.** SciML callbacks/data/cache behavior and silent keyword loss: C10–C13.
4. System lifecycle and remaining API regressions; add tests with each fix.
5. Establish reproducible benchmarks, then prioritize F01–F06 from real workloads.
