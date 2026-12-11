"""
    SolverControl
    SolverControl(;kwargs...)

Solver controls for time stepping, embedding, Newton iteration, and linear
solves.

All field names can be used as keyword arguments for
[`solve(system::VoronoiFVM.AbstractSystem; kwargs...)`](@ref); keyword
arguments override values in a passed `control` object.

Newton's method solves ``F(u)=0`` by
``u_{i+1}=u_i-d_i F'(u_i)^{-1}F(u_i)`` starting from ``u_0``, where ``d_i``
is a damping parameter.

$(TYPEDFIELDS)
"""
Base.@kwdef mutable struct SolverControl
    """
    Verbosity control. A collection of output categories is given in a string composed of the
    following letters:
    -  a: allocation warnings
    -  d: deprecation warnings
    -  e: time/parameter evolution log
    -  n: newton solver log
    -  l: linear solver log
    Alternatively, a Bool value can be given, resulting in
    - true: "neda"
    - false: "da"
    Switch off all output including deprecation warnings via `verbose=""`.
    In the output, corresponding messages are marked e.g. via '[n]', `[a]` etc. (besides of '[l]')

    For switching between printing output and logging output, see [`log_output!`](@ref) and [`print_output!`](@ref) .
    """
    verbose::Union{Bool, String} = false

    """
    Absolute tolerance for the Newton convergence measure.

    The measure is the Newton update when `updatecontrol=true` and the
    residual otherwise. By default it is the infinity norm. Terminate if ``\\Delta u_i=||u_{i+1}-u_i||_\\infty <`` `abstol`.
    """
    abstol::Float64 = 1.0e-10

    """
    Relative tolerance for the Newton convergence measure.

    The threshold is `reltol` times the measure computed in the first
    Newton iteration. The measure itself is selected by `updatecontrol`.
    Terminate if ``\\Delta u_i/\\Delta u_1<`` `reltol`.
    """
    reltol::Float64 = 1.0e-10

    """
    Maximum number of newton iterations.
    """
    maxiters::Int = 100

    """
    Tolerance for roundoff error detection:
    terminate if   ``|\\;||u_{i+1}||_1 - ||u_{i}||_1\\;|/ ||u_{i}||_1<`` `tol_round` occurred `max_round` times in a row.
    """
    tol_round::Float64 = 1.0e-10

    """
    Tolerance for monotonicity test:
    terminate with error if ``\\Delta u_i/\\Delta u_{i-1}>`` `1/tol_mono`.
    """
    tol_mono::Float64 = 1.0e-3

    """
    Initial damping parameter ``d_0``.
    To handle convergence problems, set this to a value less than 1.
    """
    damp_initial::Float64 = 1.0

    """
    Damping parameter growth factor: ``d_{i+1}=\\min(d_i\\cdot`` `max_growth` ``,1)``.
    It should be larger than 1.
    """
    damp_growth::Float64 = 1.2

    """
    Maximum number of consecutive iterations within roundoff error tolerance
    The default effectively disables this criterion.
    """
    max_round::Int = 1000

    """
    Function computing the Newton convergence measure.

    The default is the infinity norm of the degree-of-freedom vector. With
    `updatecontrol=true` it is applied to the Newton update, otherwise to the
    residual.
    """
    unorm::Function = (u) -> LinearAlgebra.norm(dofs(u), Inf) # norm for update calculation

    """
    If true (default) use newton update for convergence rate control.
    Otherwise, use the last residual. The latter may be the better choice if
    iterative linear solvers are used.
    """
    updatecontrol::Bool = true

    """
    Function computing the solution norm used for roundoff detection.

    The default is the one-norm of the degree-of-freedom vector. If its
    relative change stays below `tol_round` for `max_round` consecutive
    iterations, the nonlinear solve terminates.
    """
    rnorm::Function = (u) -> LinearAlgebra.norm(dofs(u), 1)

    """
    Solver method for linear systems (see LinearSolve.jl). If given `nothing`, as default
    are chosen: 
    - `UMFPACKFactorization()` for sparse matrices with Float64 
    - `SparspakFactorization()` for sparse matrices with  general number types.
    -  Defaults from LinearSolve.jl for tridiagonal and banded matrices 

    Any sparse direct and iterative solver available via [LinearSolve.jl](https://docs.sciml.ai/LinearSolve/stable/solvers/solvers/#Sparse-Matrices) can be chosen.

    """
    method_linear::Union{Nothing, LinearSolve.SciMLLinearSolveAlgorithm} = nothing

    """
        Relative tolerance of iterative linear solver.
    """
    reltol_linear::Float64 = 1.0e-4

    """
    Absolute tolerance of iterative linear solver.
    """
    abstol_linear::Float64 = 1.0e-8

    """
    Maximum number of iterations of linear solver
    """
    maxiters_linear::Int = 100

    """
    If true, compute a fresh factorization/preconditioner at every Newton
    iteration. If false, reuse it between Newton iterations within a step.
    """
    factorize_every_newtonstep::Bool = false

    """
    Request a fresh factorization/preconditioner every `i`-th accepted
    time/embedding step. A rejected step also forces a fresh factorization
    for the retry.

    This is independent of `factorize_every_newtonstep`, which controls
    reuse within a single nonlinear solve.
    """
    factorize_every_timestep::Int = 1

    """
    Initial parameter step for embedding.
    """
    Δp::Float64 = 1.0

    """
    Maximal parameter step size.
    """
    Δp_max::Float64 = 1.0

    """
    Minimal parameter step size.
    A target interval may end with a shorter step.
    """
    Δp_min::Float64 = 1.0e-3

    """
    Maximal parameter step size growth. 
    """
    Δp_grow::Float64 = 1.0

    """
    Parameter step decrease factor upon rejection
    """
    Δp_decrease::Float64 = 0.5

    """
    Initial time step size.
    """
    Δt::Float64 = 0.1

    """
    Maximal time step size. `fixed_timesteps!` sets this equal to `Δt`.
    """
    Δt_max::Float64 = 1.0

    """
    Minimal time step size. Reaching it can abort step-size reduction.
    A target interval may end with a shorter step.
    """
    Δt_min::Float64 = 1.0e-3

    """
    Maximal time step size growth.
    """
    Δt_grow::Float64 = 1.2

    """
    Time step decrease factor upon rejection
    """
    Δt_decrease::Float64 = 0.5

    """
    Optimal size of update for time stepping and embedding.
    The algorithm tries to keep the difference in norm between "old" and "new" 
    solutions  approximately at this value.
    """
    Δu_opt::Float64 = 0.1

    """
    Control maximum  sice of update `Δu` for time stepping and embedding relative to
    `Δu_opt`. Time steps with `Δu > Δu_max_factor*Δu_opt` will be rejected.
    """
    Δu_max_factor::Float64 = 1.2

    """
    Accept the first step at `Δt_min`/`Δp_min` even if the update-size
    rejection criterion would reject it, provided the nonlinear solve itself
    converged. This also applies to a shorter first step clipped to a target.
    """
    force_first_step::Bool = false

    """
    Number of final steps to adjust at end of time interval in order 
    to prevent breakdown of step size.
    """
    num_final_steps::Int = 5

    """
    Handle exceptions during transient solver and parameter embedding. 
    If `true`, exceptions in Newton solves are caught, the embedding resp. time step is lowered, 
    and solution is retried. Moreover, if embedding or time stepping fails (e.g. due to reaching
    minimal step size), a warning is issued, and only accepted steps are returned.

    Otherwise (by default) errors are thrown.
    """
    handle_exceptions::Bool = false

    """
    If true, store every accepted time/embedding step. If false, store only
    one result per target interval in `times`/`embed`, plus the last accepted
    state if an interval ends prematurely after making progress.
    """
    store_all::Bool = true

    """
    If true (default), keep transient/embedding states in memory. If false,
    use JLD2-backed storage where supported; see
    [`TransientSolution`](@ref).
    """
    in_memory::Bool = true

    """
    If true, record and attach Newton and transient solver histories.
    """
    log = false

    """
    Reserved edge-parameter cutoff for rectangular triangles.

    This value is passed through to the assembly interface but is currently
    unused.
    """
    edge_cutoff::Float64 = 0.0

    """
    Function `pre(sol,t)` called before time/embedding step
    """
    pre::Function = function (sol, t) end

    """
    Function `post(sol,oldsol,t,Δt)` called after successful time/embedding step
    """
    post::Function = function (sol, oldsol, t, Δt) end

    """
    Function `sample(sol,t)` called after reaching each target in `times[2:end]`
    (or `embed[2:end]`), but not for an incomplete interval.
    """
    sample::Function = function (sol, t) end

    """
    Time step error estimator. A function `Δu=delta(system,u,uold,t,Δt)` to
    calculate `Δu`.
    """
    delta::Function = (system, u, v, t, Δt) -> norm(system, u - v, Inf)

    # deprecated entries
    tol_absolute::Union{Float64, Nothing} = nothing
    tol_relative::Union{Float64, Nothing} = nothing
    damp::Union{Float64, Nothing} = nothing
    damp_grow::Union{Float64, Nothing} = nothing
    max_iterations::Union{Int, Nothing} = nothing
    tol_linear::Union{Float64, Nothing} = nothing
    max_lureuse::Union{Int, Nothing} = nothing
    mynorm::Union{Function, Nothing} = nothing
    myrnorm::Union{Function, Nothing} = nothing
    keepcurrent_linear::Union{Bool, Nothing} = nothing
end

doprint(s::String, a::Char) = contains(s, a)
const true_verbosity = "neda"
const false_verbosity = "da"
doprint(b::Bool, a::Char) = b ? doprint(true_verbosity, a) : doprint(false_verbosity, a)
doprint(c::SolverControl, a::Char) = doprint(c.verbose, a)

const key_replacements = Dict(
    :tol_absolute => :abstol,
    :tol_relative => :reltol,
    :damp => :damp_initial,
    :damp_grow => :damp_growth,
    :max_iterations => :maxiters,
    :tol_linear => :reltol_linear,
    :mynorm => :unorm,
    :myrnorm => :rnorm,
    :max_lureuse => nothing,
    :keepcurrent_linear => :factorize_every_newtonstep
)

function fix_deprecations!(control)
    # compatibility to names in SolverControl which cannot be deprecated.
    for key in keys(key_replacements)
        value = getproperty(control, key)
        if !isnothing(value)
            if !isnothing(key_replacements[key])
                if doprint(control, 'd')
                    @warn "[d]eprecated SolverControl entry '$(key)'. Please replace by '$(key_replacements[key])'."
                end
                setproperty!(control, key_replacements[key], value)
            else
                if doprint(control, 'd')
                    @warn "[d]eprecated SolverControl entry '$(key)' will be ignored."
                end
            end
            setproperty!(control, key, nothing)
        end
    end
    return
end

"""
````
fixed_timesteps!(control, Δt; grow=1.0)
````

Configure `control` for fixed time steps of size `Δt`.

The nominal, minimum, and maximum step sizes are all set to `Δt`, and
update-based step rejection is disabled by setting `Δu_opt` to `floatmax()`.
With the default `grow=1`, steps use `Δt` unless shortened to hit a target
time. The `grow` value is stored in `Δt_grow`; steps cannot grow beyond `Δt`.
"""
function fixed_timesteps!(control, Δt; grow = 1.0)
    control.Δt = Δt
    control.Δt_max = Δt
    control.Δt_min = Δt
    control.Δt_grow = grow
    control.Δu_opt = floatmax()
    return control
end

# function Base.show(io::IO, this::SolverControl)
#     for name in fieldnames(typeof(this))
#         println(io,"$(lpad(name,20)) = $(getfield(this,name))")
#     end
# end

"""
    NewtonControl

Legacy alias for [`SolverControl`](@ref).
"""
const NewtonControl = SolverControl
