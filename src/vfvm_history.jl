"""
    $(TYPEDEF)

History information for one Newton solve of a nonlinear system.

As an abstract vector, `h[i]` is the convergence measure recorded at
iteration `i` (the Newton update or residual, depending on `updatecontrol`).
Use [`summary`](@ref) and [`details`](@ref) for aggregate and per-iteration
information.

$(TYPEDFIELDS)
"""
Base.@kwdef mutable struct NewtonSolverHistory <: AbstractVector{Float64}
    """ number of Jacobi matrix factorizations """
    nlu::Int = 0

    """ number of linear iteration steps / factorization solves"""
    nlin::Int = 0

    """ Elapsed time for solution """
    time::Float64 = 0.0

    """ Elapsed time for assembly """
    tasm::Float64 = 0.0

    """ Elapsed time for linear solver: total """
    tlinsolve::Float64 = 0.0

    """ Elapsed time for linear solver: setup phase (assembly, preconditioner setup) """
    tlinsolve_setup::Float64 = 0.0

    """ Elapsed time for linear solver: solve phase """
    tlinsolve_solve::Float64 = 0.0

    """
    History of the Newton convergence measure (update norm or residual norm,
    depending on `updatecontrol`).
    """
    updatenorm = zeros(0)

    """ History of norms of ``|\\;||u_{i+1}||_1 - ||u_{i}||_1\\;|/ ||u_{i}||_1`` """
    l1normdiff = zeros(0)
end

Base.getindex(h::NewtonSolverHistory, i) = h.updatenorm[i]
Base.size(h::NewtonSolverHistory) = size(h.updatenorm)

"""
    summary(h::NewtonSolverHistory)

Return a named tuple with elapsed times, iteration count, final convergence
measure and its ratio to the first measure, final roundoff measure,
factorization count, and linear iteration count. `details(h)` returns the
per-iteration records.
"""
function Base.summary(h::NewtonSolverHistory)
    return (
        seconds = round(h.time; sigdigits = 3),
        tasm = round(h.tasm; sigdigits = 3),
        tlinsolve = round(h.tlinsolve; sigdigits = 3),
        iters = length(h.updatenorm),
        absnorm = round(h.updatenorm[end]; sigdigits = 3),
        relnorm = round(h.updatenorm[end] / h.updatenorm[1]; sigdigits = 3),
        roundoff = round(h.l1normdiff[end]; sigdigits = 3),
        factorizations = h.nlu,
        liniters = h.nlin,
    )
end

"""
    details(h::NewtonSolverHistory)

Return one named tuple per Newton iteration with the convergence measure,
the contraction relative to the previous iteration, and the roundoff
measure.
"""
function details(h::NewtonSolverHistory)
    a = []
    for i in 1:length(h)
        push!(
            a,
            (
                update = round(h[i]; sigdigits = 3), contraction = round(i > 1 ? h[i] / h[i - 1] : 1.0; sigdigits = 3),
                round = round(h.l1normdiff[i]; sigdigits = 3),
            )
        )
    end
    return a
end

#################################################################################

"""
    $(TYPEDEF)

History information for a transient solve or parameter embedding.

As an abstract vector, the object provides one [`NewtonSolverHistory`](@ref)
per accepted time/embedding step (plus the initial stationary entry in
embedding mode). `times` stores time values or embedding-parameter values,
and `updates` stores the step-control measures.

See [`summary`](@ref) and [`details`](@ref) for other ways to extract
information.

$(TYPEDFIELDS)
"""
Base.@kwdef mutable struct TransientSolverHistory <: AbstractVector{NewtonSolverHistory}
    """ Newton histories, one for each accepted time/embedding step. """
    histories = Vector{NewtonSolverHistory}(undef, 0)

    """ Time or embedding-parameter values associated with the steps. """
    times = zeros(0)

    """ Step-control measures. """
    updates = zeros(0)
end

Base.getindex(h::TransientSolverHistory, i) = h.histories[i]
Base.size(h::TransientSolverHistory) = size(h.histories)
Base.push!(h::TransientSolverHistory, hx) = push!(h.histories, hx)

"""
    summary(h::TransientSolverHistory)

Return a named tuple with aggregate timing and iteration statistics.

The first history entry is omitted from averages and maxima to exclude the
warm-up solve; `steps` and [`details`](@ref) still include every stored entry.
For embedding, the first entry can also be the separate initial stationary
solve.
"""
function Base.summary(hh::TransientSolverHistory)
    hx = view(hh, 2:length(hh))
    return (
        seconds = round(sum(h -> h.time, hx); sigdigits = 3),
        tasm = round(sum(h -> h.tasm, hx); sigdigits = 3),
        tlinsolve = round(sum(h -> h.tlinsolve, hx); sigdigits = 3),
        steps = length(hh.histories),
        iters = sum(h -> length(h.updatenorm), hx),
        maxabsnorm = round(maximum(h -> h.updatenorm[end], hx); sigdigits = 3),
        maxrelnorm = round(maximum(h -> h.updatenorm[end] / h.updatenorm[1], hx); sigdigits = 3),
        maxroundoff = round(maximum(h -> h.l1normdiff[end], hx); sigdigits = 3),
        iters_per_step = round(mean(h -> length(h.updatenorm), hx); sigdigits = 3),
        facts_per_step = round(mean(h -> h.nlu, hx); sigdigits = 3),
        liniters_per_step = round(mean(h -> h.nlin, hx); sigdigits = 3),
    )
end

"""
    details(h::TransientSolverHistory)

Return one named tuple per stored step, containing its time (or embedding
parameter), step-control measure, and Newton history summary/details.
"""
function details(hh::TransientSolverHistory)
    a = []
    for i in 1:length(hh)
        push!(
            a,
            (
                t = round(hh.times[i]; sigdigits = 3), Δu = round(hh.updates[i]; sigdigits = 3), summary = summary(hh[i]),
                detail = details(hh[i]),
            )
        )
    end
    return a
end


"""
    $(TYPEDEF)

Counters for the SciML/differential-equation interface.

`nd` counts actual shared residual/Jacobian assemblies, `njac` counts
Jacobian requests, and `nf` counts right-hand-side requests.
[`prepare_diffeq!`](@ref) initializes the counters. `details` and `summary`
return them as `(nd=..., njac=..., nf=...)`.

$(TYPEDFIELDS)
"""
Base.@kwdef mutable struct DiffEqHistory
    """ Number of shared residual/Jacobian assemblies. """
    nd = 0
    """ Number of Jacobian requests. """
    njac = 0
    """ Number of right-hand-side requests. """
    nf = 0
end

details(h::DiffEqHistory) = (nd = h.nd, njac = h.njac, nf = h.nf)
Base.summary(h::DiffEqHistory) = details(h)

"""
    history(sol)

Return the solver history stored in `sol`.

The history is populated when the solve was run with `log=true`; see
[`NewtonSolverHistory`](@ref) and [`TransientSolverHistory`](@ref).
"""
history(sol) = sol.history

"""
    history_details(sol)

Return details of solver history from last `solve` call, if `log` was set to true.
See [`details`](@ref).
"""
history_details(sol) = details(sol.history)

"""
    history_summary(sol)

Return summary of solver history from last `solve` call, if `log` was set to true.
"""
history_summary(sol) = summary(sol.history)
