"""
    $(TYPEDEF)

Dense solution storage as an `nspec × nnodes` array, where `u[ispec,inode]`
is the value of species `ispec` at node `inode`.

This is a subtype of [`AbstractSolutionArray`](@ref). The optional `history`
field holds the Newton history when the array was produced by a solver and is
`nothing` for user-created arrays.

Fields:

$(TYPEDFIELDS)
"""
mutable struct DenseSolutionArray{T, N} <: AbstractSolutionArray{T, N}
    u::Array{T, N}
    """
    Newton history, or `nothing` for arrays not produced by a solver.
    """
    history::Union{NewtonSolverHistory, Nothing}
end


"""
    DenseSolutionArray(u::Matrix)

Wrap an existing `nspec × nnodes` matrix without copying it and set
`history=nothing`.
"""
DenseSolutionArray(u::Matrix{T}) where {T} = DenseSolutionArray{T, 2}(u, nothing)

"""
    solutionarray(a::Matrix)

Wrap a dense solution matrix without copying it.
"""
solutionarray(u::Matrix{T}) where {T} = DenseSolutionArray{T, 2}(u, nothing)

"""
    DenseSolutionArray{T, 2}(nspec, nnodes)

Allocate an `nspec × nnodes` dense solution array with undefined values and
`history=nothing`.
"""
DenseSolutionArray{T, 2}(nspec::Int, nnodes::Int) where {T} = DenseSolutionArray{T, 2}(Matrix{T}(nspec, nnodes), nothing)

"""
    DenseSolutionArray{T, 2}(undef, nspec, nnodes)

Allocate an `nspec × nnodes` dense solution array, leaving its values
undefined, and set `history=nothing`. This spelling mirrors
`Array{T}(undef, ...)`; the plain two-argument constructor does the same.
"""
DenseSolutionArray{T, 2}(::UndefInitializer, nspec::Int, nnodes::Int) where {T} = DenseSolutionArray{T, 2}(Matrix{T}(undef, nspec, nnodes), nothing)


"""
    $(SIGNATURES)

Return the linear index of species `ispec` at node `K` in the dense storage.

This is the position of the value in `dofs(a)`, using column-major ordering
with species varying fastest.
"""
dof(a::DenseSolutionArray, ispec, K) = (K - 1) * size(a, 1) + ispec

"""
$(SIGNATURES)

Return a `LinearIndices` object mapping `(ispec,inode)` pairs to their
positions in `dofs(a)`.
"""
unknown_indices(a::DenseSolutionArray) = LinearIndices(a)

"""
$(SIGNATURES)

Copy the stored values and discard any solver history.
"""
Base.copy(a::DenseSolutionArray) = DenseSolutionArray(copy(a.u))

"""
$(SIGNATURES)

Allocate an array with the same shape and uninitialized values, and with no
solver history.
"""
Base.similar(a::DenseSolutionArray) = DenseSolutionArray(similar(a.u))

"""
$(SIGNATURES)

Return the stored values as a vector view in column-major order, with species
varying fastest within each node. The returned vector aliases the solution
storage and is the ordering used by the solver.
"""
dofs(a::DenseSolutionArray) = vec(a.u)
dofs(a::Array) = vec(a)

"""
$(TYPEDSIGNATURES)

Add residual value into global degree of freedom

(Internal method)
"""
_add(U::DenseSolutionArray, idof, val) = U[CartesianIndices(U)[idof]] += val

"""
$(TYPEDSIGNATURES)

Set residual value for global degree of freedom

(Internal method)
"""
_set(U::DenseSolutionArray, idof, val) = U[CartesianIndices(U)[idof]] = val

##################################################################
