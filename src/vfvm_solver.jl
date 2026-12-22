#
# See
# https://discourse.julialang.org/t/is-it-possible-to-detect-if-julia-is-ahead-of-time-precompiling/78631
#
is_precompiling() = ccall(:jl_generating_output, Cint, ()) == 1

"""
$(SIGNATURES)

Solve one stationary, implicit-Euler, or parameter-embedding step.

The work arrays in `state` are mutated. `solution` is the output array and
`oldsol` serves both as the initial iterate and, for transient assembly, as
the old time-level solution; the initial contents of `solution` are therefore
overwritten. On return, `solution` contains the accepted iterate and its
`history` field holds the resulting [`NewtonSolverHistory`](@ref).
The solution and work arrays are assumed to have the same DOF layout.

`time` is the physical time, `tstep` the implicit-Euler step (`Inf` for
stationary assembly), `embedparam` the embedding parameter, `params` the
callback parameter vector, and `istep_factorize` the factorization-reuse
counter. Throw [`ConvergenceError`](@ref) if the nonlinear iteration does not
converge.
"""
function solve_step!(
        state,
        solution, # old time step solution resp. initial value
        oldsol, # old time step solution resp. initial value
        control,
        time,
        tstep,
        embedparam,
        params,
        istep_factorize
    )
    nlhistory = NewtonSolverHistory()
    tasm = 0.0
    tlinsolve = 0.0
    t = @elapsed begin
        copyto!(dofs(solution), dofs(oldsol))
        residual = state.residual
        update = state.update
        _initialize!(solution, state.system, state.data; time, λ = embedparam, params)

        Tv = eltype(solution)
        method_linear = state.system.matrixtype == :sparse ? control.method_linear : nothing
        if isnothing(method_linear) && state.system.matrixtype == :sparse
            if Tv != Float64
                method_linear = SparspakFactorization()
            else
                method_linear = UMFPACKFactorization() # seems to do the best pivoting
            end
        end

        oldnorm = 1.0
        converged = false
        damp = 1.0
        if !state.system.is_linear
            if doprint(control, 'n')
                if control.updatecontrol
                    _info("  [n]ewton: #it(lin)  |update| cont3tion   |round| #rd")
                else
                    _info("  [n]ewton: #it(lin)  |r3dual| cont3tion   |round| #rd")
                end
            end
            damp = control.damp_initial
            rnorm = control.rnorm(solution)
        end

        nlu_reuse = 0
        nround = 0
        tolx = 0.0
        ncalloc = 0
        nballoc = 0
        neval = 0
        niter = 1

        while niter <= control.maxiters
            # Create Jacobi matrix and RHS for Newton iteration
            try
                invalidate_state!(state)
                tasm += @elapsed nca, nba, nev = eval_and_assemble(
                    state.system,
                    solution,
                    oldsol,
                    residual,
                    state.matrix,
                    state.generic_matrix,
                    state.dudp,
                    time,
                    tstep,
                    embedparam,
                    state.data,
                    params;
                    edge_cutoff = control.edge_cutoff,
                    workspaces = assembly_workspaces!(state),
                )
                ncalloc += nca
                nballoc += nba
                neval += nev
            catch err
                if isa(err, InterruptException)
                    rethrow(err)
                elseif (control.handle_exceptions)
                    _warn(err, stacktrace(catch_backtrace()))
                    throw(AssemblyError())
                else
                    rethrow(err)
                end
            end


            # The matrix and right-hand side change at every Newton iteration.
            # reuse_precs controls only whether the existing factorization or
            # preconditioner may be reused for the linear solve.
            reuse_precs = (!control.factorize_every_newtonstep && niter > 1) || (istep_factorize % control.factorize_every_timestep != 0)

            if !control.updatecontrol
                norm = control.unorm(residual)
            end

            tlinsolve += @elapsed _solve_linear!(
                dofs(update),
                state,
                nlhistory,
                control,
                method_linear,
                state.matrix,
                dofs(residual),
                reuse_precs
            )

            dofs(solution) .-= damp * dofs(update)

            if state.system.is_linear
                converged = true
                break
            end

            damp = min(damp * control.damp_growth, 1.0)

            if control.updatecontrol
                norm = control.unorm(update)
            end
            # Freeze the relative tolerance against the first convergence
            # measure. dnorm is the relative change of the solution one-norm
            # and nround counts consecutive iterations at roundoff level.
            if tolx == 0.0
                tolx = norm * control.reltol
            end
            dnorm = 1.0
            rnorm_new = control.rnorm(solution)
            if rnorm > 1.0e-50
                dnorm = abs((rnorm - rnorm_new) / rnorm)
            end

            if dnorm < control.tol_round
                nround = nround + 1
            else
                nround = 0
            end

            if control.log
                push!(nlhistory.l1normdiff, dnorm)
                push!(nlhistory.updatenorm, norm)
            end
            if doprint(control, 'n')
                if control.reltol_linear < 1.0
                    itstring = @sprintf("  [n]ewton: % 3d(% 3d)", niter, nlhistory.nlin)
                else
                    itstring = @sprintf("it=% 3d", niter)
                end
                if niter == 1
                    cstring = "         "
                else
                    cstring = @sprintf("%.3e", norm / oldnorm)
                end
                if control.max_round > 0
                    out = @sprintf(
                        "%s %.3e %s %.3e % 2d",
                        itstring,
                        norm,
                        cstring,
                        dnorm,
                        nround
                    )
                    _info(out)
                else
                    out = @sprintf(
                        "%s %.3e %s",
                        itstring,
                        norm,
                        cstring
                    )
                    _info(out)
                end
            end
            if niter > 1 && norm / oldnorm > 1.0 / control.tol_mono
                converged = false
                break
            end

            if norm < control.abstol || norm < tolx
                converged = true
                break
            end
            oldnorm = norm
            rnorm = rnorm_new

            if nround > control.max_round
                converged = true
                break
            end
            niter = niter + 1
        end
        if !converged
            throw(ConvergenceError())
        end
    end
    if control.log
        nlhistory.time = t
        nlhistory.tlinsolve = tlinsolve
        nlhistory.tasm = tasm
    end

    if neval > 0
        if ncalloc ÷ neval + nballoc ÷ neval > 0 && doprint(control, 'a') && !is_precompiling() && check_allocs()
            _warn("[a]llocations in assembly loop: cells: $(ncalloc ÷ neval), bfaces: $(nballoc ÷ neval)")
        end
    end

    if doprint(control, 'n') && !state.system.is_linear
        _info("  [n]ewton: $(round(t, sigdigits = 3)) seconds asm: $(round(100 * tasm / t, sigdigits = 3))%, linsolve: $(round(100 * tlinsolve / t, sigdigits = 3))%")
    end

    if doprint(control, 'l') && state.system.is_linear
        _info("  [l]inear($(nameof(typeof(method_linear)))): $(round(t, sigdigits = 3)) seconds")
    end

    solution.history = nlhistory
    return solution
end

"""
$(SIGNATURES)

In-place residual and Jacobian evaluation for an existing `SystemState`.

Assemble `state.residual` and `state.matrix` at `u`, using `u` also as the old
time-level solution. If `init_dirichlet=true`, first adjust `u` so the
Dirichlet boundary conditions of the system are satisfied. `params`, `t`,
`tstep`, and `embed` are passed to the assembly. Return
`flush!(state.matrix)`.
"""
function evaluate_residual_and_jacobian!(state, u; params = Float64[], t = 0.0, tstep = Inf, embed = 0.0, init_dirichlet = false)
    invalidate_state!(state)
    if init_dirichlet
        _initialize_dirichlet!(u, state.system, state.data; time = t, λ = embed, params)
    end
    eval_and_assemble(
        state.system,
        u,
        u,
        state.residual,
        state.matrix,
        state.generic_matrix,
        state.dudp,
        t,
        tstep,
        embed,
        state.data,
        params;
        workspaces = assembly_workspaces!(state),
    )
    return flush!(state.matrix)
end


"""
    evaluate_residual_and_jacobian(system,u;
                                   params=Float64[], t=0.0, tstep=Inf,
                                   embed=0.0, init_dirichlet=false)

Evaluate the residual and Jacobian at the solution value `u` and return
copies as `(residual, matrix)`.

The residual is a solution-shaped array and the matrix is an
`ExtendableSparseMatrix`. Keyword arguments are forwarded to
[`evaluate_residual_and_jacobian!`](@ref); in particular,
`init_dirichlet=true` adjusts `u` to satisfy the system's Dirichlet boundary
conditions before evaluation.
"""
function evaluate_residual_and_jacobian(sys, u; kwargs...)
    state = SystemState(sys)
    evaluate_residual_and_jacobian!(state, u; kwargs...)
    return copy(state.residual), copy(state.matrix)
end


"""
$(SIGNATURES)

Drive an implicit-Euler transient solve or a parameter-embedding solve.

If `transient=true`, `lambdas` contains the target times. If
`transient=false`, it contains target embedding-parameter values and `time`
is the fixed physical time. `inival` is copied for the initial state. In
transient mode, initialize its Dirichlet and inactive values at the first time
before storing it and using it as the old time-level solution. Each accepted
step is solved with [`solve_step!`](@ref). Return a
[`TransientSolution`](@ref).

The step-size controller retries failed or rejected steps, records history
when `control.log=true`, and may return a partial solution if the minimum
step size is reached. Partial output contains only accepted states, and
`control.sample` is called only for completed target intervals.
`params` is forwarded to the physics callbacks. The
behavior of `store_all`, `force_first_step`, and the step-size controls is
described by [`SolverControl`](@ref).
"""
function solve_transient!(
        state,
        inival,
        lambdas;
        control = SolverControl(),
        transient = true, # choose between transient and stationary (embedding) case
        time = 0.0,
        params = zeros(0),
        kwargs...,
    )

    # rounding in output
    rd(x) = round(x; sigdigits = 5)

    # Set initial value of Δλ etc
    if transient # λ is time
        λstr = "t"
        Δλ = control.Δt
        Δλ_min = control.Δt_min
        Δλ_max = control.Δt_max
        Δλ_grow = control.Δt_grow
        Δλ_decrease = control.Δt_decrease
    else  # λ is embedding parameter
        λstr = "p"
        Δλ = control.Δp
        Δλ_min = control.Δp_min
        Δλ_max = control.Δp_max
        Δλ_grow = control.Δp_grow
        Δλ_decrease = control.Δp_decrease
    end
    Δu_opt = control.Δu_opt
    Δu_max_factor = control.Δu_max_factor

    allhistory = TransientSolverHistory()

    solution = copy(inival)
    oldsolution = copy(inival) # we need a copy as it is later overwritten
    istep_factorize = 0
    t0 = 0.0
    if transient
        # Transient mode only installs and stores the initial state. The
        # first step is handled by the common evolution loop below.
        _initialize!(solution, state.system, state.data; time = Float64(lambdas[1]), λ = 0.0, params)
        copyto!(dofs(oldsolution), dofs(solution))
        tsol = TransientSolution(Float64(lambdas[1]), copy(solution); in_memory = control.in_memory)
    else
        # Embedding mode first performs and records a stationary solve at
        # lambdas[1]. Its history can therefore contain one extra entry.
        # If not transient, solve for first embedding lambdas[1]
        _initialize_dirichlet!(solution, state.system, state.data; time, λ = Float64(lambdas[1]), params)
        control.pre(solution, Float64(lambdas[1]))
        t0 = @elapsed solution = solve_step!(
            state,
            solution,
            oldsolution,
            control,
            time,
            Inf,
            Float64(lambdas[1]),
            params,
            istep_factorize
        )

        control.post(solution, oldsolution, lambdas[1], 0)

        if control.log
            push!(allhistory, solution.history)
            push!(allhistory.times, lambdas[1])
            Δu = control.delta(state.system, solution, oldsolution, lambdas[1], 0)
            push!(allhistory.updates, Δu)
        end
        copyto!(dofs(oldsolution), dofs(solution))

        tsol = TransientSolution(Float64(lambdas[1]), copy(solution); in_memory = control.in_memory)
    end


    if doprint(control, 'e')
        _info("[e]volution: start in $(extrema(lambdas))")
    end

    λ0 = 0
    istep = 0
    solved = false
    interrupted = false
    # Outer loop over embedding params/ time values
    t1 = @elapsed for i in 1:(length(lambdas) - 1)
        Δλ = max(Δλ, Δλ_min)
        λstart = lambdas[i]
        λend = lambdas[i + 1]
        λ = Float64(λstart)

        # Inner loop between two embedding params/time values
        while λ < λend
            solved = false
            λ0 = λ
            Δu = 0.0

            # Try to solve, possibly with stepsize decrease
            while !solved
                # Target intervals can be shorter than the nominal minimum step.
                Δλ = min(Δλ, Δλ_max, λend - λ0)
                solved = true
                forced = false
                errored = false
                try # check for non-converging newton
                    λ = λ0 + Δλ
                    control.pre(solution, λ)

                    if transient # λ is time
                        _time = λ
                        _tstep = Δλ
                        _embedparam = 0.0
                    else # λ is embedding parameter
                        _time = time
                        _tstep = Inf
                        _embedparam = λ
                    end
                    solution = solve_step!(
                        state,
                        solution,
                        oldsolution,
                        control,
                        _time,
                        _tstep,
                        _embedparam,
                        params,
                        istep_factorize
                    )
                catch err
                    errmsg = "Solver problem at $(λstr)=$(λ |> rd), Δ$(λstr)=$(Δλ |> rd):\n$(err) \nRetrying with smaller step size."
                    if (control.handle_exceptions)
                        if isa(err, InterruptException)
                            _warn("Interrupted", stacktrace(catch_backtrace()))
                            interrupted = true
                        else
                            _warn(errmsg, stacktrace(catch_backtrace()))
                        end
                    else
                        throw(ErrorException(errmsg))
                    end
                    solved = false
                    errored = true
                end
                if solved
                    Δu = control.delta(state.system, solution, oldsolution, λ, Δλ)
                    if Δu > Δu_max_factor * Δu_opt
                        solved = false
                    end
                    istep_factorize = istep_factorize + 1
                end
                if !solved
                    if Δλ <= Δλ_min || Δλ ≈ Δλ_min
                        if !(control.force_first_step && istep == 0)
                            errmsg = """
                            At $(λstr)=$(λ |> rd): Δ$(λstr)_min=$(Δλ_min |> rd) reached while Δu/Δu_opt=$(Δu / Δu_opt |> rd).
                            Returning prematurely before $(λstr)[end]=$(lambdas[end] |> rd) 
                            """
                            if control.handle_exceptions
                                _warn(errmsg)
                            else
                                throw(ErrorException(errmsg))
                            end
                            break # give up lowering stepsize, break out if "while !solved" loop
                        elseif !errored
                            if doprint(control, 'e')
                                _info("[e]volution:  forced first timestep: Δu/Δu_opt=$(Δu / Δu_opt |> rd)")
                            end
                            forced = true
                            solved = true
                        else
                            errmsg = "Convergence problem in first timestep"
                            if control.handle_exceptions
                                _warn(errmsg)
                            else
                                throw(ErrorException(errmsg))
                            end
                            break
                        end
                    elseif interrupted
                        break
                    else
                        # reduce time step
                        Δλ = max(Δλ_min, Δλ * Δλ_decrease)
                        # force factorization
                        istep_factorize = 0
                        if doprint(control, 'e')
                            out = @sprintf("[e]volution:  Δu/Δu_opt=%.3e => retry: Δ%s=%.3e\n", Δu / Δu_opt, λstr, Δλ)
                            _info(out)
                        end
                    end
                end
            end # while !solved

            # Advance step
            if solved
                istep = istep + 1
                if doprint(control, 'e')
                    out = @sprintf(
                        "[e]volution: step=%d %s=%.3e Δ%s=%.3e Δu=%.3e\n",
                        istep,
                        λstr,
                        λ,
                        λstr,
                        Δλ,
                        Δu
                    )
                    _info(out)
                end
                if control.log
                    push!(allhistory, solution.history)
                    push!(allhistory.updates, Δu)
                    push!(allhistory.times, λ)
                end
                if control.store_all
                    append!(tsol, λ, copy(solution))
                end
                control.post(solution, oldsolution, λ, Δλ)
                copyto!(dofs(oldsolution), dofs(solution))

                # Adjust last timesteps, so there will be no accidental
                # very small timestep
                steps_to_go = ceil((λend - λ) / Δλ)
                λ_predict = λend - λ
                if steps_to_go < control.num_final_steps
                    λ_predict = (λend - λ) / steps_to_go
                end

                # see fixed_timesteps!()
                if Δλ_max ≈ Δλ_min
                    λ_predict = Δλ_max
                end

                if λ < λend
                    #  ### account for close last timestep
                    Δλ = min(
                        Δλ_max,
                        Δλ * Δλ_grow,
                        Δλ * Δu_opt / (Δu + 1.0e-14),
                        λ_predict,
                        λend - λ
                    )

                    # adjust for roundoff error, so there will be no accidental
                    # very tiny timestep
                    if isapprox(λ + Δλ, λend; atol = 1.0e-15, rtol = 1.0e-15)
                        Δλ = λend - λ
                    end
                end
            else
                # Discard the failed trial and retain the last accepted state/time.
                λ = λ0
                copyto!(dofs(solution), dofs(oldsolution))
                break # break out of inner loop over timestep
            end # if solved
        end # while λ<λ_end

        if !control.store_all && λ > tsol.t[end] # store only new accepted progress
            append!(tsol, λ, copy(solution))
        end

        if solved
            control.sample(solution, λ)
            if !(λ ≈ lambdas[i + 1]) # check end of interval has been reached in inner loop
                _warn("λ=$(λ), lambdas[i+1]=$(lambdas[i + 1])")
            end
        else
            break # emergency exit
        end
    end # for i = 1:(length(lambdas)-1), end outer loop

    if doprint(control, 'e')
        _info("[e]volution:  $(round(t0 + t1, sigdigits = 3)) seconds")
    end

    tsol.history = allhistory
    return tsol
end


#####################################################################
"""
    solve!(state; kwargs...)

Built-in solution method for [`VoronoiFVM.System`](@ref).  

Solve the finite-volume system associated with `state`, mutating the state
and returning the solution.

For the keyword arguments see [`VoronoiFVM.solve`](@ref).
"""
function CommonSolve.solve!(
        state::SystemState;
        inival = 0,
        data = nothing,
        params = zeros(0),
        control = SolverControl(),
        time = 0.0,
        tstep = Inf,
        kwargs...,
    )
    fix_deprecations!(control)
    if isa(inival, Number) || isa(inival, Matrix)
        inival = unknowns(state.system; inival = inival)
    elseif !isdensesystem(state.system) && isa(inival, SparseMatrixCSC)
        inival = SparseSolutionArray(inival)
    elseif !isunknownsof(inival, state.system)
        @error "wrong type of inival: $(typeof(inival))"
    end

    unsupported = Symbol[]
    for pair in kwargs
        if first(pair) != :times &&
                first(pair) != :embed
            if hasfield(SolverControl, first(pair))
                setproperty!(control, first(pair), last(pair))
            else
                push!(unsupported, first(pair))
            end
        end
    end
    _warn_unsupported_kwargs("solve!", unsupported)

    if !isnothing(data)
        state.data = data
    end
    state.params .= params


    return if haskey(kwargs, :times) && !isnothing(kwargs[:times])
        solve_transient!(
            state,
            inival,
            kwargs[:times];
            control,
            transient = true,
            params,
            time = kwargs[:times][1]
        )
    elseif haskey(kwargs, :embed) && !isnothing(kwargs[:embed])
        solve_transient!(
            state,
            inival,
            kwargs[:embed];
            transient = false,
            control,
            params,
            time,
        )
    else
        solve_step!(
            state,
            unknowns(state.system),
            inival,
            control,
            time,
            tstep,
            0.0,
            params,
            0
        )
    end
end

"""
    solve(system; kwargs...)
    
Built-in solution method for [`VoronoiFVM.System`](@ref).  
    
Keyword arguments:
- General for all solvers 
   - `inival` (default: 0) : Array created via [`unknowns`](@ref) or  number giving the initial value.
   - `control` (default: `SolverControl()`): Pass an instance of
    [`SolverControl`](@ref)
   -  All elements of [`SolverControl`](@ref) can be used as kwargs. Eventually overwrites values given via `control`
   - `params`: Parameters (Parameter handling is experimental and may change)
   - Unsupported keywords emit a warning and are ignored for compatibility.
    
- __Stationary solver__:
  Invoked if neither `times` nor `embed`, nor `tstep` are given as keyword argument.
  - `time` (default: `0.0`): Set time value.
  Returns a [`DenseSolutionArray`](@ref) or [`SparseSolutionArray`](@ref)

- __Embedding (homotopy) solver__: Invoked if `embed` kwarg is given.
  Use homotopy embedding + damped Newton's method  to 
  solve a stationary problem or to solve series of parameter dependent problems.
  Parameter step control is performed according to solver control data.  Keyword arguments and default values are:
  - `embed` (default: `nothing` ): vector of parameter values to be reached exactly
  In addition,  all kwargs of the implicit Euler solver (besides `times`) are handled, including `handle_exceptions` (see below).  
  Step size control is performed based on the parameters `Δp, Δp_max, Δp_min, Δp_grow, Δp_decrease, Δu_opt, Δu_max_factor`.
  Returns a transient solution object `sol` containing the stored solution(s),  see [`TransientSolution`](@ref).

- __Implicit Euler transient solver__: Invoked if `times` kwarg is given.
  Use implicit Euler method  + damped   Newton's method  to 
  solve time dependent problem. Time step control is performed
  according to solver control data.  kwargs and default values are:
  - `times` (default: `nothing` ): vector of time values to be reached exactly
  - `pre` (default: `(sol,t)->nothing` ):  callback invoked before each time step
  - `post`  (default:  `(sol,oldsol, t, Δt)->nothing` ): callback invoked after each time step
  - `sample` (default:  `(sol,t)->nothing` ): callback invoked after timestep for all times in `times[2:end]`.
  - `delta` (default:  `(system, u,v,t, Δt)->norm(sys,u-v,Inf)` ):  Value  used to control the time step size `Δu`
  Step size control is performed based on the parameters `Δt, Δt_max, Δt_min, Δt_grow, Δt_decrease, Δu_opt, Δu_max_factor`.
  If `control.handle_exceptions` is true, if time step solution  throws an error,
  stepsize  is lowered, and  step solution is called again with a smaller time value.
  If `control.Δt<control.Δt_min`, solution is aborted with error.
  Returns a transient solution object `sol` containing the stored solution,  see [`TransientSolution`](@ref).
  
- __Implicit Euler timestep solver__.  Invoked if `tstep` kwarg is given. Solve one time step of the implicit Euler method.
  - `time` (default: `0`): Set time value. 
  - `tstep`: time step
  Returns a [`DenseSolutionArray`](@ref) or [`SparseSolutionArray`](@ref)
"""
function CommonSolve.solve(sys::AbstractSystem; data = sys.physics.data, kwargs...)
    state = SystemState(sys; data)
    return solve!(state; kwargs...)
end
