"""
$(TYPEDEF)

Structure holding the mutable work arrays and solver state for a finite
volume system.

The state bundles the current solution, residual, Newton update, Jacobian,
parameter derivatives, linear-solver cache, local assembly workspaces, and
history. Reusing a state avoids reallocating these arrays and local AD
preparations between solves. Assembly workspaces are private to each state
and partition and refresh their callback context on every assembly.
Callbacks, geometry, species/parameter layout, and partitioning must remain
fixed for the state's lifetime; create a new state after changing them.

Type parameters:
- `Tv`: element type of the solution and matrix entries;
- `Tp`: element type of the parameter vector;
- `TMatrix`: matrix type used for the Jacobian;
- `TGenericMatrix`: matrix type used for the generic operator;
- `TSolArray`: solution-shaped array type (`Matrix` or sparse matrix);
- `TData`: type of user data.

Type fields:
$(TYPEDFIELDS)
"""
mutable struct SystemState{
        Tv, Tp, TMatrix <: AbstractMatrix{Tv},
        TGenericMatrix, TSolArray <: AbstractMatrix{Tv}, TData,
    }

    """
    Related finite volume system
    """
    system::System

    """
    User data 
    """
    data::TData

    """
    Current solution, shaped like the system's unknown array.
    """
    solution::TSolArray

    """
    Jacobian matrix for the nonlinear problem.
    """
    matrix::TMatrix

    """
    Sparse matrix holding the generic-operator Jacobian, or `nothing`.
    """
    generic_matrix::TGenericMatrix

    """
    Parameter derivatives; one solution-shaped array per parameter.
    """
    dudp::Vector{TSolArray}

    """
    Newton update, shaped like `solution`.
    """
    update::TSolArray

    """
    Nonlinear residual, shaped like `solution`.
    """
    residual::TSolArray

    """
    Cached LinearSolve problem/factorization data.
    """
    linear_cache::Any

    """
    Lazily built `AssemblyWorkspaces` of state-private local buffers and AD preparations,
    or `nothing` before the first assembly.
    """
    assembly_workspaces::Any

    """
    Current parameter values passed to physics callbacks.
    """
    params::Vector{Tp}

    """
    Hash of the latest cached assembly inputs; zero marks an invalid cache.
    """
    uhash::UInt64

    """
    History record for the SciML/differential-equation interface.
    """
    history::Union{DiffEqHistory, Nothing}

end


"""
    state_hash(state, u, t)

Return the hash of the assembly inputs for `state` at solution `u` and time `t`.

The hash includes the solution, physical time, parameters, user data, boundary
arrays, and the identities of the physics and precomputed assembly data.
It does not modify `state` or require a solver history. Use
[`invalidate_state!`](@ref) for in-place data or callback-captured value changes not reflected
by their hashes.
"""
function state_hash(state::SystemState, u, t, system = state.system)
    # Assembly uses value(t), so ignore wrappers but retain the physical time.
    # Grid rebuilding replaces assembly data; physics! replaces the physics.
    return hash(
        (
            u, value(t), state.params, state.data,
            system.boundary_values, system.boundary_factors,
            objectid(system.physics), objectid(system.assembly_data),
            objectid(system.boundary_assembly_data),
        )
    )
end


"""
    invalidate_state!(state)

Invalidate the state's cached residual and Jacobian and return `state`.

Only the numerical-cache hash is cleared; local assembly preparations, work
arrays, and the linear-solver cache are unchanged.

Call this after mutating user data or callback-captured values
in place, or directly modifying assembly work arrays. Parameter and
boundary-array values and data replacement are tracked
automatically. Built-in state solves/evaluations and [`prepare_diffeq!`](@ref)
also invalidate the cache automatically.

The built-in stationary and implicit-Euler solvers do not use this cache
themselves, but overwrite the same `state.residual` and `state.matrix` work
arrays used by the SciML interface. Their automatic invalidation protects
mixed reuse of one `SystemState`: returning to an existing SciML problem, or
directly calling [`eval_rhs!`](@ref) or [`eval_jacobian!`](@ref), at a previously
cached `(u,t)` must reassemble rather than reuse overwritten arrays. Creating
a new `ODEFunction`/`ODEProblem` already refreshes the cache through
[`prepare_diffeq!`](@ref).

This does not update an existing `ODEFunction`'s constant mass matrix or
Jacobian prototype, or rebuild local assembly preparations. Rebuild the
`ODEFunction`/`ODEProblem` when storage coefficients or sparsity change;
create a new state after changing callbacks, geometry, or the system layout.
"""
function invalidate_state!(state::SystemState)
    state.uhash = zero(UInt64)
    return state
end


"""
    SystemState(Tv, system; data=system.physics.data,
                params=zeros(system.num_parameters),
                matrixtype=system.matrixtype)

Create the work state for a finite volume system.

`Tv` is the value type of the unknowns and matrix entries, and `system` is
the finite-volume system to solve.

Keyword arguments:
- `data`: user data passed to physics callbacks. Default:
  `system.physics.data`;
- `params`: initial parameter vector. Its length must equal
  `system.num_parameters`;
- `matrixtype`: `:auto`, `:sparse`, `:tridiagonal`, or `:banded`. The default
  is `system.matrixtype`.
"""
function SystemState(
        ::Type{Tu}, system::AbstractSystem{Tv, Tc, Ti, Tm};
        data = system.physics.data,
        params = zeros(system.num_parameters),
        matrixtype = system.matrixtype
    ) where {Tu, Tv, Tc, Ti, Tm}
    _complete!(system)

    if (length(params) != system.num_parameters)
        error("length(params)!=system.num_parameters")
    end

    nspec = size(system.node_dof, 1)
    n = num_dof(system)

    # With :auto, sparse systems and multidimensional grids use sparse
    # storage. A one-dimensional dense system can use a tridiagonal matrix
    # for one species and a banded matrix for several species.
    if matrixtype == :auto
        if !isdensesystem(system) || dim_grid(system.grid) > 1
            matrixtype = :sparse
        else
            if nspec == 1
                matrixtype = :tridiagonal
            else
                matrixtype = :banded
            end
        end
    end

    if matrixtype == :tridiagonal
        matrix = Tridiagonal(zeros(Tu, n - 1), zeros(Tu, n), zeros(Tu, n - 1))
    elseif matrixtype == :banded
        matrix = BandedMatrix{Tu}(Zeros(n, n), (2 * nspec - 1, 2 * nspec - 1))
        # elseif matrixtype==:multidiagonal
        #     system.matrix=mdzeros(Tv,n,n,[-1,0,1]; blocksize=nspec)
    else # :sparse
        if num_partitions(system.grid) == 1
            matrix = ExtendableSparseMatrixCSC{Tu, Tm}(n, n)
        else
            matrix = MTExtendableSparseMatrixCSC{Tu, Tm}(n, n, num_partitions(system.grid))
        end
    end

    if has_generic_operator(system)
        generic_matrix = similar(sparsity_pattern(system.generic_matrix_prep), Tv)
    else
        generic_matrix = nothing
    end

    solution = unknowns(Tu, system)
    residual = unknowns(Tu, system)
    update = unknowns(Tu, system)
    dudp = [unknowns(Tu, system) for i in 1:(system.num_parameters)]
    return SystemState(
        system, data, solution,
        matrix, generic_matrix, dudp,
        residual, update, nothing, nothing, params, zero(UInt64), nothing
    )
end


"""
    SystemState(system; kwargs...)

Shortcut for creating state with value type defined by `Tv` type parameter of system
"""
SystemState(system::AbstractSystem{Tv, Tc, Ti, Tm}; kwargs...) where {Tv, Tc, Ti, Tm} = SystemState(Tv, system; kwargs...)

"""
    assembly_workspaces!(state, data=state.data)

Initialize local preparations once per state and reuse them thereafter.
Each state owns its workspaces; partitions never share mutable geometry, AD
configurations, or local buffers. Callbacks and system structure must remain
fixed. Assembly refreshes time, embedding, parameters, and current data, including
replacement data of the same type, without rebuilding preparations.
"""
function assembly_workspaces!(state::SystemState, data = state.data)
    (; system, solution, assembly_workspaces) = state
    if isnothing(assembly_workspaces)
        assembly_workspaces = AssemblyWorkspaces(system, eltype(solution), data)
        state.assembly_workspaces = assembly_workspaces
    end
    return assembly_workspaces
end

"""
    similar(state; data=state.data)

Create a fresh work state for the same system.

Numerical solution, residual, update, and parameter-derivative arrays are
newly allocated, while parameter values are copied. For a sparse Jacobian,
the column-pointer and row-index arrays are shared with `state` while the
numerical values are independent, avoiding a repeated sparsity-pattern
computation. The new state has no linear-solver cache, assembly workspace,
or history. `data` is shared by default.
"""
function Base.similar(state::SystemState; data = state.data)
    system = state.system
    solution = similar(state.solution)
    if issparse(state.matrix)
        csc = SparseMatrixCSC(state.matrix)
        # Reuse the immutable sparsity structure and allocate only new
        # numerical values.
        cscnew = SparseMatrixCSC(csc.m, csc.n, csc.colptr, csc.rowval, similar(csc.nzval))
        matrix = ExtendableSparseMatrix(cscnew)
    else
        matrix = similar(state.matrix)
    end
    if isnothing(state.generic_matrix)
        generic_matrix = nothing
    else
        generic_matrix = similar(state.generic_matrix)
    end
    # similar(state.dudp) would only create an uninitialized vector of
    # solution-array references, so allocate each parameter derivative
    # explicitly. Parameter values themselves are copied.
    dudp = [similar(du) for du in state.dudp]
    residual = similar(state.residual)
    update = similar(state.update)
    linear_cache = nothing
    params = copy(state.params)
    uhash = zero(UInt64)
    history = nothing
    return SystemState(
        system, data, solution,
        matrix, generic_matrix, dudp,
        residual, update, linear_cache, nothing, params, uhash, history
    )
end
