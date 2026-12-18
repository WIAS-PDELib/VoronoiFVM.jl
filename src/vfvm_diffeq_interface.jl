"""
    $(SIGNATURES)

Evaluate the residual and Jacobian at `(u,t)` if this state has not already
been assembled.

The cache key includes `u`, physical time, parameters, state data, boundary
arrays, and the identities of the physics and precomputed assembly data.
Use [`invalidate_diffeq!`](@ref) for other in-place data/callback changes.
Evaluation uses `tstep=Inf`, since the ODE solver represents the time
derivative through the mass matrix. The first actual assembly increments
`state.history.nd`.
"""
# Specialize the cache check on the concrete system type to avoid boxing its fields.
@inline _eval_res_jac!(state, u, t) = _eval_res_jac!(state, u, t, state.system)

function _eval_res_jac!(state, u, t, system)
    # Assembly uses value(t), so ignore wrappers but retain the physical time.
    # Grid rebuilding replaces assembly data; physics! replaces the physics.
    uhash = hash(
        (
            u, value(t), state.params, state.data,
            system.boundary_values, system.boundary_factors,
            objectid(system.physics), objectid(system.assembly_data),
            objectid(system.boundary_assembly_data),
        )
    )
    if iszero(state.uhash) || uhash != state.uhash
        invalidate_diffeq!(state)
        ur = reshape(u, system)
        eval_and_assemble(
            system, ur, ur, state.residual,
            state.matrix, state.generic_matrix,
            state.dudp, value(t), Inf, 0.0, state.data, state.params
        )
        state.uhash = uhash
        state.history.nd += 1
    end
    return nothing
end

"""
$(SIGNATURES)

Evaluate the right-hand side for the SciML ODE/DAE interface.

Set `du .= -F(u,t)`, where `F` is the assembled residual with `tstep=Inf`.
Storage is represented separately by [`mass_matrix`](@ref). The shared
assembly cache is reused when possible and `state.history.nf` is incremented.
"""
function eval_rhs!(du, u, state, t)
    _eval_res_jac!(state, u, t)
    du .= -dofs(state.residual)
    state.history.nf += 1
    return nothing
end

"""
$(SIGNATURES)

Evaluate the Jacobian for the SciML ODE/DAE interface.

Set `J` to `-∂F/∂u` at `(u,t)`, reusing the residual/Jacobian assembly cache
when possible, and increment `state.history.njac`.
"""
function eval_jacobian!(J, u, state, t)
    _eval_res_jac!(state, u, t)
    # Need to implement broadcast for ExtendableSparse.
    J .= -state.matrix.cscmatrix
    state.history.njac += 1
    return nothing
end

"""
$(SIGNATURES)

Assemble the constant mass matrix for a SciML `ODEFunction`.

The storage and boundary-storage Jacobians are evaluated at the zero state
and assembled into a matrix with the same sparsity pattern as
`state.matrix`. Return a `Diagonal` if the assembled matrix is diagonal and
the sparse matrix otherwise.

This matrix is constant. A state-dependent nonlinear storage term therefore
cannot be represented exactly by this mass-matrix form.
"""
function mass_matrix(state::SystemState{Tv, TMatrix, TSolArray, TData}) where {Tv, TMatrix, TSolArray, TData}
    physics = state.system.physics
    data = state.data
    node = Node(state.system)
    bnode = BNode(state.system)
    nspecies = num_species(state.system)
    ndof = num_dof(state.system)
    stor_eval = ResJacEvaluator(physics, data, :storage, zeros(Tv, nspecies), node, nspecies)
    bstor_eval = ResJacEvaluator(physics, data, :bstorage, zeros(Tv, nspecies), bnode, nspecies)

    U = unknowns(state.system; inival = 0)
    M = similar(state.matrix)
    asm_res(idof, ispec) = nothing
    asm_param(idof, ispec, iparam) = nothing

    for item in nodebatch(state.system.assembly_data)
        for inode in noderange(state.system.assembly_data, item)
            _fill!(node, state.system.assembly_data, inode, item)
            @views evaluate!(stor_eval, U[:, node.index])
            jac_stor = jac(stor_eval)
            asm_jac(idof, jdof, ispec, jspec) = _addnz(M, idof, jdof, jac_stor[ispec, jspec], node.fac)
            assemble_res_jac(node, state.system, asm_res, asm_jac, asm_param)
        end
    end

    if isnontrivial(bstor_eval)
        for item in nodebatch(state.system.boundary_assembly_data)
            for ibnode in noderange(state.system.boundary_assembly_data, item)
                _fill!(bnode, state.system.boundary_assembly_data, ibnode, item)
                K = bnode.index
                @views evaluate!(bstor_eval, U[:, K])
                jac_bstor = jac(bstor_eval)
                asm_jac(idof, jdof, ispec, jspec) = _addnz(M, idof, jdof, jac_bstor[ispec, jspec], bnode.fac)
                assemble_res_jac(bnode, state.system, asm_res, asm_jac, asm_param)
            end
        end
    end
    return isdiag(M) ? Diagonal([M[i, i] for i in 1:ndof]) : M
end
"""
$(SIGNATURES)
Prepare a system state for the SciML ODE/DAE interface.

Reset `state.history` to a [`DiffEqHistory`](@ref), complete the system, and
evaluate at `(jacval,tjac)` to establish the Jacobian sparsity pattern.
Return the resulting Jacobian prototype `state.matrix`.
"""
function prepare_diffeq!(state, jacval, tjac)
    state.history = DiffEqHistory()
    invalidate_diffeq!(state)
    _complete!(state.system)
    _eval_res_jac!(state, jacval, tjac)
    flush!(state.matrix)
    return state.matrix
end

###################################################################################################
# API

"""
     ODEFunction(state; jacval=unknowns(state.system; inival=0), tjac=0)

Create a SciML `ODEFunction` in mass-matrix form for a `SystemState`.

The right-hand side is `-F` and the Jacobian is `-∂F/∂u`; the storage term
is supplied separately by [`mass_matrix`](@ref). `jacval` and `tjac` are
passed to [`prepare_diffeq!`](@ref) to establish the Jacobian prototype.

Defined in VoronoiFVM.jl.
"""
function SciMLBase.ODEFunction(state::SystemState; jacval = unknowns(state.system; inival = 0), tjac = 0)
    massmatrix = mass_matrix(state)
    jac_prototype = prepare_diffeq!(state, dofs(jacval), tjac)
    return SciMLBase.ODEFunction(
        eval_rhs!;
        jac = eval_jacobian!,
        jac_prototype,
        mass_matrix = massmatrix
    )
end

"""
     ODEFunction(system; jacval=unknowns(system,inival=0),tjac=0)
    
Create an [ODEFunction](https://diffeq.sciml.ai/stable/basics/overview/#Defining-Problems)
in [mass matrix form](https://diffeq.sciml.ai/stable/solvers/dae_solve/#OrdinaryDiffEq.jl-(Mass-Matrix))
to be handled by ODE solvers from [DifferentialEquations.jl](https://github.com/SciML/DifferentialEquations.jl).

Parameters:
- `system`: A [`VoronoiFVM.System`](https://WIAS-PDELib.github.io/VoronoiFVM.jl/stable/system/#VoronoiFVM.System-Tuple{ExtendableGrid})
- `jacval` (optional): Initial value. Default is a zero vector. Consider to  pass a stationary solution at time `tjac`.
- `tjac` (optional): tjac, Default: 0

The `jacval` and `tjac` are passed  for a first evaluation of the Jacobian, allowing to detect
the sparsity pattern which is passed to the solver.

Defined in VoronoiFVM.jl.
"""
SciMLBase.ODEFunction(sys::System; kwargs...) = SciMLBase.ODEFunction(SystemState(sys); kwargs...)

"""
    ODEProblem(state, inival, tspan; params = state.params, callback = SciMLBase.CallbackSet())

Create an [ODEProblem](https://diffeq.sciml.ai/stable/basics/overview/#Defining-Problems) from  a
system state. Both `params` and `callback` are keyword arguments: `params` is
copied into `state.params`, `callback` is passed on to SciML. See
[`SciMLBase.ODEProblem(sys::VoronoiFVM.System, inival, tspan;kwargs...)`](@ref)
for more documentation.

Defined in VoronoiFVM.jl.
"""
function SciMLBase.ODEProblem(
        state::SystemState, inival, tspan;
        params = state.params, callback = SciMLBase.CallbackSet()
    )
    state.params .= params
    odefunction = SciMLBase.ODEFunction(state; jacval = dofs(inival), tjac = tspan[1])
    return SciMLBase.ODEProblem(odefunction, dofs(inival), tspan, state; callback)
end

"""
    ODEProblem(system, inival, tspan; params = zeros(system.num_parameters), kwargs...)

Create an [ODEProblem](https://diffeq.sciml.ai/stable/basics/overview/#Defining-Problems)
in [mass matrix form](https://diffeq.sciml.ai/stable/solvers/dae_solve/#OrdinaryDiffEq.jl-(Mass-Matrix))
which can  be handled by ODE solvers from [DifferentialEquations.jl](https://github.com/SciML/DifferentialEquations.jl).

Parameters:
- `system`: A [`VoronoiFVM.System`](https://WIAS-PDELib.github.io/VoronoiFVM.jl/stable/system/#VoronoiFVM.System-Tuple{ExtendableGrid})
- `inival`: Initial value. Consider to  pass a stationary solution at `tspan[1]`.
- `tspan`: Time interval

Keyword arguments:
- `params`: (optional) parameter vector. Default: zeros
- `kwargs...`: passed on to the [`SystemState`](@ref) based method, e.g.
  `callback` for an [ODE solver callback](https://diffeq.sciml.ai/stable/features/callback_functions/#Using-Callbacks)

The method returns an [ODEProblem](https://diffeq.sciml.ai/stable/basics/overview/#Defining-Problems) which can be solved
by [solve()](https://diffeq.sciml.ai/stable/basics/common_solver_opts/).

Defined in VoronoiFVM.jl.
"""
function SciMLBase.ODEProblem(
        sys::System, inival, tspan;
        params = zeros(sys.num_parameters), kwargs...
    )
    return SciMLBase.ODEProblem(SystemState(sys), inival, tspan; params, kwargs...)
end

"""
    reshape(ode_solution, system; times=nothing, state=nothing)
Create a [`TransientSolution`](@ref) from a SciML ODE solution, restoring the
species/node structure ignored by the ODE solver.

If `times` is given, evaluate `ode_solution` at those times first. The
returned `TransientSolution` uses its own linear interpolation, so
`reshaped_sol(t)` does not reproduce a higher-order interpolation available
from `ode_solution`. If `state` is supplied, its history is attached to the
result.

Defined in VoronoiFVM.jl.
"""
function Base.reshape(sol::AbstractDiffEqArray, sys::AbstractSystem; times = nothing, state = nothing)
    if isnothing(times)
        tsol = TransientSolution([reshape(sol.u[i], sys) for i in 1:length(sol.u)], sol.t)
    else
        isol = sol(times)
        tsol = TransientSolution([reshape(isol[i], sys) for i in eachindex(times)], times)
    end
    if !isnothing(state)
        tsol.history = state.history
    end
    return tsol
end
