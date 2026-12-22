#################################################################
"""
$(TYPEDEF)

Solution storage for a `SparseSystem`.

Only degrees of freedom which are active at a node have stored entries. The
sparse matrix has one row per species and one column per node; its `nzval`
vector is the degree-of-freedom vector used by the solver. Inactive species
return `NaN` from `a[ispec,inode]`.

Fields:

$(TYPEDFIELDS)
"""
mutable struct SparseSolutionArray{T, N, Ti} <: AbstractSolutionArray{T, N}
    """
    Sparse matrix holding actual data.
    """
    u::SparseMatrixCSC{T, Ti}

    """
    Newton history, or `nothing` for arrays not produced by a solver.
    """
    history::Union{NewtonSolverHistory, Nothing}
end

"""
    $(TYPEDSIGNATURES)

Wrap an existing sparse matrix without copying it and set `history=nothing`.
"""
SparseSolutionArray(a::SparseMatrixCSC{Tv, Ti}) where {Tv, Ti} = SparseSolutionArray{Tv, 2, Ti}(a, nothing)

"""
    solutionarray(a::SparseMatrixCSC)

Wrap a sparse solution matrix without copying it.
"""
solutionarray(a::SparseMatrixCSC{Tv, Ti}) where {Tv, Ti} = SparseSolutionArray{Tv, 2, Ti}(a, nothing)

"""
$(TYPEDEF)

Index accessor mapping `(ispec,inode)` pairs to positions in the sparse
solution's active degree-of-freedom vector.
"""
struct SparseSolutionIndices
    a::SparseSolutionArray
end

"""
$(SIGNATURES)

Return an index view for a sparse solution array.

`unknown_indices(a)[ispec,inode]` is the index into `dofs(a)`, or `0` if the
species is inactive at that node.
"""
unknown_indices(a::SparseSolutionArray) = SparseSolutionIndices(a)

Base.getindex(idx::SparseSolutionIndices, i, j) = dof(idx.a, i, j)

##################################################################
"""
$(SIGNATURES)

Return the active degree-of-freedom values as a vector. The ordering of this
vector defines the indices returned by `unknown_indices(a)`. The returned
vector aliases the sparse matrix storage.
"""
dofs(a::SparseSolutionArray) = a.u.nzval
dofs(a::SparseMatrixCSC) = a.nzval

Base.size(a::SparseSolutionArray) = size(a.u)

"""
    fill!(a::SparseSolutionArray, value)

Fill stored degrees of freedom with `value` and return `a`. Inactive entries
still read as `NaN`; the sparsity pattern and solver history are unchanged.
"""
function Base.fill!(a::SparseSolutionArray, value)
    fill!(dofs(a), value)
    return a
end

##################################################################
"""
$(SIGNATURES)

Copy the stored values while reusing the sparsity-structure arrays. The
solver history is shared with the original array.
"""
function Base.copy(this::SparseSolutionArray{T, N, Ti}) where {T, N, Ti}
    return SparseSolutionArray{T, N, Ti}(
        SparseMatrixCSC(
            this.u.m,
            this.u.n,
            this.u.colptr,
            this.u.rowval,
            Base.copy(this.u.nzval)
        ), this.history
    )
end


"""
$(SIGNATURES)

Create an array with the same sparsity pattern and uninitialized stored
values. The solver history is `nothing`.
"""
function Base.similar(this::SparseSolutionArray{T, N, Ti}) where {T, N, Ti}
    return SparseSolutionArray{T, N, Ti}(
        SparseMatrixCSC(
            this.u.m,
            this.u.n,
            this.u.colptr,
            this.u.rowval,
            Base.similar(this.u.nzval)
        ), nothing
    )
end
##################################################################
"""
$(SIGNATURES)

Return the index of species `i` at node `j` in `dofs(a)`, or `0` if that
degree of freedom is inactive.
"""
function dof(a::SparseSolutionArray, i, j)
    A = a.u
    coljfirstk = Int(A.colptr[j])
    coljlastk = Int(A.colptr[j + 1] - 1)
    searchk = searchsortedfirst(A.rowval, i, coljfirstk, coljlastk, Base.Order.Forward)
    if searchk <= coljlastk && A.rowval[searchk] == i
        return searchk
    end
    return 0
end

##################################################################
"""
$(SIGNATURES)

Set the value at position `i` in `dofs(a)` to `v`. Unlike
`a[ispec,inode] = v`, this method addresses the active degree-of-freedom
vector directly.
"""
function setdof!(a::SparseSolutionArray, v, i::Integer)
    return a.u.nzval[i] = v
end

##################################################################
"""
$(SIGNATURES)

Return the value at position `i` in `dofs(a)`.
"""
getdof(a::SparseSolutionArray, i::Integer) = a.u.nzval[i]

"""
$(SIGNATURES)

Elementwise difference of two sparse solution arrays. The result has no
solver history.
"""
Base.:-(a::SparseSolutionArray, b::SparseSolutionArray) = SparseSolutionArray(a.u - b.u)

"""
$(SIGNATURES)

Elementwise sum of two sparse solution arrays. The result has no solver
history.
"""
Base.:+(a::SparseSolutionArray, b::SparseSolutionArray) = SparseSolutionArray(a.u + b.u)

##################################################################
"""
$(SIGNATURES)

Set an active degree of freedom.

If species `ispec` is inactive at `inode`, leave the storage unchanged and
return `nothing`. This deliberate no-op behavior allows broadcast assignment
over arrays which also contain inactive entries.
"""
function Base.setindex!(a::SparseSolutionArray, v, ispec::Int, inode::Int)
    searchk = dof(a, ispec, inode)
    if searchk > 0
        setdof!(a, v, searchk)
        return a
    end
    # Inactive degrees of freedom are deliberately ignored so that broadcast
    # assignments can cover the full rectangular species-by-node array.
end

##################################################################
"""
$(SIGNATURES)

Return the value of an active degree of freedom, or `NaN` if species `ispec`
is inactive at `inode`.

Use `dof(a, ispec, inode)` to distinguish an inactive degree of freedom from
an active one whose stored value happens to be `NaN`.
"""
function Base.getindex(a::SparseSolutionArray, ispec::Int, inode::Int)
    searchk = dof(a, ispec, inode)
    if searchk > 0
        return getdof(a, searchk)
    end
    # NaN is a convenient sentinel for plotting arrays with inactive entries.
    return NaN
end

"""
$(TYPEDSIGNATURES)

Add residual value into global degree of freedom

(internal)
"""
_add(U::SparseSolutionArray, idof, val) = U.u.nzval[idof] += val

"""
$(TYPEDSIGNATURES)

Set residual value for global degree of freedom

(internal)
"""
_set(U::SparseSolutionArray, idof, val) = U.u.nzval[idof] = val
