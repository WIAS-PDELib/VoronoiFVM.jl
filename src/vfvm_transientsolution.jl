"""
$(TYPEDEF)

Abstract supertype for time-dependent solutions.

`A` is the storage type for the sequence of solution states and `B` the
storage type for the corresponding times. Concrete types implement
`AbstractDiffEqArray`-style indexing and may additionally provide
interpolation through `sol(t)`.
"""
abstract type AbstractTransientSolution{T, N, A, B} <: AbstractDiffEqArray{T, N, A} end

"""
$(TYPEDEF)

A sequence of solution states together with their times and solver history.

`u` stores the states, `t` their time (or embedding-parameter) values, and
`history` the associated nonlinear/transient solver history. The states can be
held in memory or, for supported dense arrays, in a JLD2-backed
[`VectorOfDiskArrays`](@ref).

## Fields
$(TYPEDFIELDS)

## Interface

Objects of this type adhere to the `AbstractDiffEqArray` interface. For
indexing and interpolation, see the
[SciML solution interface](https://diffeq.sciml.ai/stable/basics/solution/).

In particular, a `TransientSolution` `sol` can be accessed as follows:
- `sol.u[i]` contains the solution state for stored step `i`;
- `sol[ispec, :, i]` contains component `ispec` at step `i`;
- `sol[ispec, ix, i]` contains component `ispec` at node `ix` and step `i`;
- `sol(t)` returns a linearly interpolated state, or `nothing` outside the
  stored interval; see `_interpolate`;
- `sol.t[i]` is the time associated with step `i`.
"""
mutable struct TransientSolution{T, N, A, B} <: AbstractTransientSolution{T, N, A, B}
    """
    Stored solution states, in memory or JLD2-backed storage.
    """
    u::A

    """
    Time or embedding-parameter values associated with the states.
    """
    t::B

    """
    Solver history from the built-in or SciML solver.
    """
    history::Union{TransientSolverHistory, DiffEqHistory}
end


function TransientSolution(vec::AbstractVector{T}, ts, ::NTuple{N}) where {T, N}
    return TransientSolution{eltype(T), N, typeof(vec), typeof(ts)}(vec, ts, TransientSolverHistory())
end

TransientSolution(vec::AbstractVector, ts::AbstractVector) = TransientSolution(vec, ts, (size(vec[1])..., length(vec)))

@doc """
    append!(tsol::AbstractTransientSolution, t, sol)

Append `sol` as the state at time `t`.

`sol` is stored by reference and is not copied. If the same work array is
reused by a time-stepping loop, append `copy(sol)` instead. For
`AbstractSolutionArray` inputs, the underlying matrix `sol.u` is stored.
"""
Base.append!

Base.append!(s::AbstractTransientSolution, t::Real, sol::AbstractArray) = push!(s.t, t), push!(s.u, sol)

Base.append!(s::AbstractTransientSolution, t::Real, sol::AbstractSolutionArray) = append!(s, t, sol.u)

(sol::AbstractTransientSolution)(t) = _interpolate(sol, t)

"""
$(SIGNATURES)

Linearly interpolate a transient solution at time `t`.

Return the first state when `t` is approximately the first stored time. For
other times inside the interval, return a newly allocated state obtained by
linear interpolation; when `t` coincides with a stored time level, its value
equals the stored state. Return `nothing` outside the stored interval.

The tolerance at the first time level prevents roundoff from turning
`sol(sol.t[1])` into an out-of-range query.
Stored snapshots are assumed to have the same DOF layout.
"""
function _interpolate(sol, t)
    if isapprox(t, sol.t[1]; atol = 1.0e-10 * abs(sol.t[2] - sol.t[1]))
        return sol.u[1]
    end
    idx = searchsortedfirst(sol.t, t)
    if idx == 1 || idx > length(sol)
        # Searchsortedfirst returning 1 means t < t[1]; returning length+1
        # means t > t[end]. In both cases no interpolation stencil is available.
        return nothing
    end
    if t == sol.t[idx - 1]
        return sol[idx - 1]
    else
        retval = similar(sol.u[idx])
        dt = sol.t[idx] - sol.t[idx - 1]
        a = (sol.t[idx] - t) / dt
        b = (t - sol.t[idx - 1]) / dt
        # All snapshots use the same DOF layout.
        dofs(retval) .= a .* dofs(sol.u[idx - 1]) .+ b .* dofs(sol.u[idx])
        return retval
    end
end

"""
$(TYPEDEF)

Append-only vector-like storage for arrays written to a JLD2 file.

Element `i` is stored as the dataset `string(i)`. With `keep_open=false`, the
file is opened for each access; otherwise the open `JLD2.JLDFile` is reused.
The object's finalizer closes an open file and deletes `fname`.
"""
mutable struct VectorOfDiskArrays{T} <: AbstractVector{T}
    fname::String
    file::Union{JLD2.JLDFile, Nothing}
    n::Int64
end

function Base.push!(v::VectorOfDiskArrays, obj)
    v.n += 1
    return if isnothing(v.file)
        jldopen(v.fname, "a+") do file
            file[string(v.n)] = obj
        end
    else
        v.file[string(v.n)] = obj
    end
end

Base.size(v::VectorOfDiskArrays) = (v.n,)
Base.length(v::VectorOfDiskArrays) = v.n
Base.eltype(v::VectorOfDiskArrays{T}) where {T} = T
function Base.getindex(v::VectorOfDiskArrays, i)
    return if isnothing(v.file)
        jldopen(v.fname, "r") do file
            file[string(i)]
        end
    else
        v.file[string(i)]
    end
end

function Base.getindex(v::VectorOfDiskArrays, i::Colon)
    return if isnothing(v.file)
        jldopen(v.fname, "r") do file
            [file[string(j)] for j in 1:v.n]
        end
    else
        [v.file[string(j)] for j in 1:v.n]
    end
end

_tempname() = Base.VERSION < v"1.4" ? tempname() : tempname(pwd()) * ".jld2"

"""
````
VectorOfDiskArrays(firstobj;
                   keep_open=true,
                   fname=tempname(pwd())*".jld2")
````

Create disk-backed vector storage containing `firstobj` as element 1.

- `keep_open=true` keeps the JLD2 file open for the lifetime of the object;
  `false` opens it only while reading or writing.
- `fname` names the backing file.

The file is closed and removed when the object is garbage-collected. The
returned object is an append-only `AbstractVector` whose `push!` writes a new
numbered JLD2 dataset.
"""
function VectorOfDiskArrays(obj::AbstractArray{T}; keep_open = true, fname = _tempname()) where {T}
    file = jldopen(fname, "a+")
    file[string(1)] = obj
    if !keep_open
        close(file)
        file = nothing
    end
    v = VectorOfDiskArrays{T}(fname, file, 1)
    # The finalizer owns both resources: the optional open file handle and the
    # temporary JLD2 file itself.
    finalizer(v -> (isnothing(v.file) ? nothing : close(v.file); rm(v.fname; force = true)), v)
    return v
end

function Base.append!(s::AbstractTransientSolution{T, N, VectorOfDiskArrays{T}, B}, t::Real, sol::AbstractArray) where {T, N, B}
    return push!(s.t, t), push!(s.u, sol)
end

function Base.append!(s::AbstractTransientSolution{T, N, VectorOfDiskArrays{T}, B}, t::Real, sol::AbstractSolutionArray) where {T, N, B}
    return append!(s, t, sol.u)
end


"""
````
TransientSolution(t0, inival;
                  in_memory=true,
                  keep_open=true,
                  fname=tempname(pwd())*".jld2")
````

Construct a transient solution with initial state `inival` at time `t0`.

- `in_memory=true` (default) keeps all states in memory.
- `in_memory=false` uses JLD2-backed [`VectorOfDiskArrays`](@ref) for dense
  arrays. Sparse solution arrays remain in memory because their storage model
  is not supported by the disk-backed vector.
- `keep_open` controls whether the backing file remains open; it is only
  relevant for disk-backed storage.
- `fname` names the backing file. The file is removed when the storage object
  is garbage-collected.
"""
function TransientSolution(
        t0::Number,
        inival::AbstractArray{T};
        in_memory = true,
        keep_open = true,
        fname = _tempname()
    ) where {T}
    return if !in_memory && !isa(inival, SparseSolutionArray)
        TransientSolution(VectorOfDiskArrays(inival; keep_open = keep_open, fname = fname), [t0])
    else
        TransientSolution([inival], [t0])
    end
end

TransientSolution(t0::Number, inival::AbstractSolutionArray{T, N}; kwargs...) where {T, N} = TransientSolution(t0, inival.u; kwargs...)
