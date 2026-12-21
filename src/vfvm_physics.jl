##########################################################
"""
$(TYPEDEF)

Abstract supertype for physics callback collections.

A physics object holds the flux, storage, reaction, source, boundary, and
optional generic-operator callbacks together with user data and outflow
configuration. See [`Physics`](@ref).
"""
abstract type AbstractPhysics end

##########################################################
"""
$(TYPEDEF)

Optional abstract supertype for user data passed to physics callbacks.

User data need not inherit from this type. Subtyping it only enables the
convenience `show` method which prints field names and values.
"""
abstract type AbstractData{Tv} end

myround(x; kwargs...) = round(x; kwargs...)
myround(x::Vector; kwargs...) = myround.(x; kwargs...)
myround(s::Symbol; kwargs...) = ":$(s)"
myround(i::Int; kwargs...) = i
myround(b::Bool; kwargs...) = b
myround(::Nothing; kwargs...) = "nothing"
myround(f::Function; kwargs...) = string(f)

function showstruct(io::IO, this::AbstractData)
    println(io, "$(string(nameof(typeof(this))))(")
    for name in fieldnames(typeof(this))
        println(io, "$name = $(myround(getfield(this, name), sigdigits = 5)), ")
    end
    println(io, ")")
    return nothing
end


"""
    $(TYPEDSIGNATURES)

Pretty print [`AbstractData`](@ref)
"""
Base.show(io::IO, ::MIME"text/plain", this::AbstractData) = showstruct(io, this)


"""
    nofunc(args...)

No-op sentinel for an absent physics callback. Evaluators compare callback
identity against `nofunc` to avoid invoking trivial terms.
"""
function nofunc(args...) end

"""
    default_storage(f, u, node, data)

Default storage callback `f .= u`, corresponding to unit capacity for every
species.
"""
function default_storage(f, u, node, data)
    return f .= u
end


##########################################################
"""
````
struct Physics
````

Physics data record with the following fields:

$(TYPEDFIELDS)
"""
mutable struct Physics{
        Flux <: Function,
        Reaction <: Function,
        EdgeReaction <: Function,
        Storage <: Function,
        Source <: Function,
        BFlux <: Function,
        BReaction <: Function,
        BSource <: Function,
        BStorage <: Function,
        BOutflow <: Function,
        GenericOperator <: Function,
        GenericOperatorSparsity <: Function,
        Data,
    } <: AbstractPhysics
    """
    Flux between neighboring control volumes: `flux(f,u,edge,data)`
    should return in `f[i]` the flux of species i along the edge joining circumcenters
    of neighboring control volumes.  u is a  2D array such that for species i,
    `u[i,1]` and `u[i,2]` contain the unknown values at the corresponding ends of the edge.
    """
    flux::Flux

    """
    Storage term (term under time derivative): `storage(f,u,node,data)`

    It should return in `f[i]` the storage term for the i-th equation. `u[i]` contains the value of
    the i-th unknown.
    """
    storage::Storage

    """
    Reaction term: `reaction(f,u,node,data)`

    It should return in `f[i]` the reaction term for the i-th equation. `u[i]` contains the value of
    the i-th unknown.
    """
    reaction::Reaction

    """
    Edge reaction term: `edgereaction(f,u,edge,data)`

    It should return in `f[i]` the reaction term for the i-th equation. `u[i]` contains the value of
    the i-th unknown.  u is a  2D array such that for species i,
    `u[i,1]` and `u[i,2]` contain the unknown values at the corresponding ends of the edge.
    """
    edgereaction::EdgeReaction

    """
    Source term: `source(f,node,data)`.

    It should return the in `f[i]` the value of the source term for the i-th equation.
    """
    source::Source

    """
    Flux between neighboring control volumes on the boundary. Called on edges
    fully adjacent to the boundary: `bflux(f,u,bedge,data)
    """
    bflux::BFlux

    """
    Boundary reaction term: `breaction(f,u,node,data)`
    Similar to reaction, but restricted to the inner or outer boundaries.
    """
    breaction::BReaction

    """
    Boundary source term: `bsource(f,node,data)`.

    It should return in `f[i]` the value of the source term for the i-th equation.
    """
    bsource::BSource

    """
    Boundary storage term: `bstorage(f,u,node,data)`
    Similar to storage, but restricted to the inner or outer boundaries.
    """
    bstorage::BStorage

    """
    Outflow boundary term  `boutflow(f,u,edge,data)`
    This function is called for edges (including interior ones) which have at least one ode
    on one of the outflow boundaries. Within this function,
    [`outflownode`](@ref) and  [`isoutflownode`](@ref) can be used to identify
    that node.  There is some ambiguity in the case that both nodes are outflow
    nodes, in that case it is assumed that the contribution is zero.
    """
    boutflow::BOutflow

    """
    List (Vector) of boundary regions which carry outflow boundary conditions.
    Influences when `boutflow` is called.
    """
    outflowboundaries::Vector{Int}

    """
    Generic operator `generic_operator(f,u,sys,data)`.
    This operator acts on the full solution `u` of a system. Sparsity
    is detected automatically  unless `generic_operator_sparsity` is given.
    """
    generic_operator::GenericOperator

    """
    Function defining the sparsity structure of the generic operator.
    This should return the sparsity pattern of the `generic_operator`.
    """
    generic_operator_sparsity::GenericOperatorSparsity

    """
    User data (parameters).
    This allows to pass various parameters to the callback functions.
    """
    data::Data

end

##########################################################

"""
````
Physics(; data=nothing,
          flux=nofunc,
          storage=default_storage,
          reaction=nofunc,
          edgereaction=nofunc,
          source=nofunc,
          bflux=nofunc,
          breaction=nofunc,
          bsource=nofunc,
          bstorage=nofunc,
          boutflow=nofunc,
          outflowboundaries=Int[],
          generic_operator=nofunc,
          generic_operator_sparsity=nofunc)
````

Construct a physics callback collection.

The callback keywords correspond to the fields of [`Physics`](@ref):
`bflux` is the boundary-edge flux. The legacy names `generic` and
`generic_sparsity` are aliases for `generic_operator` and
`generic_operator_sparsity`; conflicting alias values raise `ArgumentError`.
Unspecified callbacks are the no-op `nofunc`, except `storage`, which defaults
to `default_storage`, i.e. unit storage. `data` is passed to every
callback, and `outflowboundaries` lists the boundary regions on which
`boutflow` is evaluated.

Unsupported keywords emit a warning and are ignored for compatibility.
For how the callbacks are used during assembly, see
[`VoronoiFVM.System(grid::ExtendableGrid; kwargs...)`](@ref).
"""
function Physics(;
        data = nothing,
        flux::Function = nofunc,
        reaction::Function = nofunc,
        edgereaction::Function = nofunc,
        storage::Function = default_storage,
        source::Function = nofunc,
        bflux::Function = nofunc,
        breaction::Function = nofunc,
        bsource::Function = nofunc,
        bstorage::Function = nofunc,
        boutflow::Function = nofunc,
        outflowboundaries::Vector{Int} = Int[],
        generic::Function = nofunc,
        generic_sparsity::Function = nofunc,
        generic_operator::Function = generic,
        generic_operator_sparsity::Function = generic_sparsity,
        kwargs...
    )
    if generic !== nofunc && generic !== generic_operator
        throw(ArgumentError("conflicting generic and generic_operator callbacks"))
    end
    if generic_sparsity !== nofunc && generic_sparsity !== generic_operator_sparsity
        throw(ArgumentError("conflicting generic_sparsity and generic_operator_sparsity callbacks"))
    end
    _warn_unsupported_kwargs("Physics", keys(kwargs))
    return Physics(
        flux,
        storage,
        reaction,
        edgereaction,
        source,
        bflux,
        breaction,
        bsource,
        bstorage,
        boutflow,
        outflowboundaries,
        generic_operator,
        generic_operator_sparsity,
        data,
    )
end

"""
    Physics(physics, data)

Return a copy of `physics` with the same callbacks and outflow settings but
with the user data replaced by `data`.
"""
function Physics(physics::Physics, data)
    return Physics(
        physics.flux,
        physics.storage,
        physics.reaction,
        physics.edgereaction,
        physics.source,
        physics.bflux,
        physics.breaction,
        physics.bsource,
        physics.bstorage,
        physics.boutflow,
        physics.outflowboundaries,
        physics.generic,
        physics.generic_sparsity,
        data,
    )
end


"""
$(SIGNATURES)

Return `true` if `physics.boutflow` is not the `nofunc` sentinel.
"""
hasoutflow(physics::Physics) = physics.boutflow != nofunc

"""
$(SIGNATURES)

Print a compact representation of a physics object, including its data type,
non-trivial callbacks, and configured outflow boundaries.
"""
function Base.show(io::IO, physics::AbstractPhysics)
    str = "Physics("
    if !isnothing(physics.data)
        str = str * "data=$(typeof(physics.data)), "
    end

    # function addfunc(func, name)
    #     if func != nofunc
    #         str = str * ", $(name)=$(nameof(func))"
    #     end
    # end

    for name in fieldnames(typeof(physics))
        if (name != :data)  && (name != :outflowboundaries)  && getfield(physics, name) != nofunc
            str = str * "$(name)=$(nameof(getfield(physics, name))), "
        end
    end
    if length(physics.outflowboundaries) > 0
        str = str * "outflowboundaries=$(physics.outflowboundaries)"
    end
    str = str * ")"
    return print(io, str)
end

"""
    $(TYPEDEF)

Abstract supertype for wrappers which evaluate physics callbacks with a
uniform result/Jacobian interface.
"""
abstract type AbstractEvaluator end

"""
$(TYPEDEF)

    CallbackWrapper(callback, geom, data)

Mutable callable wrapper for a local physics callback. Calling it with `(y)`
evaluates a source; calling it with `(y, u)` evaluates a solution-dependent
callback. Both forms zero the result before invoking the callback.

Replacing `data` with another value of the same type leaves the wrapper's type
unchanged, allowing evaluators to reuse their ForwardDiff configurations.
Each evaluator owns its wrapper; no data reference box is needed.

$(TYPEDFIELDS)
"""
mutable struct CallbackWrapper{F <: Function, G, D} <: Function
    """Physics callback, fixed for the wrapper's lifetime."""
    callback::F
    """Mutable node or edge geometry passed to the callback."""
    geom::G
    """Current user data, refreshed directly before assembly."""
    data::D
end

function (wrapper::CallbackWrapper)(y)
    (; callback, geom, data) = wrapper
    y .= 0
    callback(rhs(geom, y), geom, data)
    return nothing
end

function (wrapper::CallbackWrapper)(y, u)
    (; callback, geom, data) = wrapper
    y .= 0
    ## for ii in ..  uu[geom.speclist[ii]]=u[ii]
    callback(rhs(geom, y), unknowns(geom, u), geom, data)
    ## for ii in .. y[ii]=y[geom.speclist[ii]]
    return nothing
end

"""
    $(TYPEDEF)

Evaluator for physics callbacks which only require residual values.

The wrapper normalizes source-style callbacks (no unknown argument) and
solution-dependent callbacks to the same `evaluate!`/`res` interface. The
result vector is zeroed before every invocation because callbacks may write
only their active entries.

$(TYPEDFIELDS)
"""
struct ResEvaluator{Tv <: Number, Func <: Function, G} <: AbstractEvaluator
    """Callable callback wrapper with directly refreshable user data."""
    fwrap::Func
    """ pre-allocated result """
    y::Vector{Tv}
    """ Geometry object # geometry (node, edge...)"""
    geom::G
    """ number of species """
    nspec::Int

    """ Is the function not nofunc """
    isnontrivial::Bool
end

"""
     ResEvaluator(physics, data, symb, uproto, geom, nspec)

Construct a residual evaluator.

- `physics`: physics object containing the callback;
- `data`: user data passed to the callback;
- `symb`: symbol naming the callback field, such as `:flux` or `:reaction`;
- `uproto`: prototype of the local unknown vector;
- `geom`: node, boundary node, edge, or boundary edge being assembled;
- `nspec`: number of species in the local result.
"""
function ResEvaluator(physics, data, symb::Symbol, uproto::Vector{Tv}, geom, nspec::Int) where {Tv}
    func = getproperty(physics, symb)
    fwrap = CallbackWrapper(func, geom, data)
    isnontrivial = (func != nofunc)
    y = zeros(Tv, nspec)
    return ResEvaluator(fwrap, y, geom, nspec, isnontrivial)
end

"""
$(TYPEDSIGNATURES)

Evaluate a solution-dependent callback and store its residual in `res(e)`.
The input `u` is interpreted in the local geometry layout.
"""
function evaluate!(e::ResEvaluator, u)
    e.isnontrivial ? e.fwrap(e.y, u) : nothing
    return nothing
end

"""
$(TYPEDSIGNATURES)

Evaluate a source-style callback (which has no unknown argument) and store
its residual in `res(e)`.
"""
function evaluate!(e::ResEvaluator)
    e.isnontrivial ? e.fwrap(e.y) : nothing
    return nothing
end

"""
$(TYPEDSIGNATURES)

Return the residual vector stored in the evaluator.
"""
res(e::ResEvaluator) = e.y

"""
    $(TYPEDEF)

Evaluator for physics callbacks which provides both residual values and
their Jacobian with respect to the local unknowns.

ForwardDiff writes the value and Jacobian into a preallocated
`DiffResults.DiffResult`. As for [`ResEvaluator`](@ref), the residual is
zeroed before each callback invocation.

$(TYPEDFIELDS)
"""
struct ResJacEvaluator{Tv <: Number, Func <: Function, Cfg, Res, G} <: AbstractEvaluator
    """Callable callback wrapper with directly refreshable user data."""
    fwrap::Func
    """ ForwardDiff.JacobianConfig """
    config::Cfg
    """ DiffResults.JacobianResult"""
    result::Res
    """ pre-allocated result """
    y::Vector{Tv}
    """ Geometry object # geometry (node, edge...)"""
    geom::G
    """ number of species """
    nspec::Int
    """ Is the function not nofunc """
    isnontrivial::Bool
end

"""
    $(SIGNATURES)

Construct a residual/Jacobian evaluator.

The arguments are the same as for
[`ResEvaluator`](@ref)`(physics,data,symb,uproto,geom,nspec)`. `uproto` also
defines the Jacobian's column layout, and `nspec` its number of rows.
ForwardDiff's chunk heuristic bounds dual width without changing callback-array
indexing. The `nofunc` sentinel uses lazy zero derivatives and no AD configuration.
"""
function ResJacEvaluator(physics, data, symb::Symbol, uproto::Vector{Tv}, geom, nspec) where {Tv}
    func = getproperty(physics, symb)
    fwrap = CallbackWrapper(func, geom, data)

    isnontrivial = (func != nofunc)

    y = zeros(Tv, nspec)
    # Absent callbacks need zero values, not dual buffers or an AD preparation.
    jac = isnontrivial ? zeros(Tv, nspec, length(uproto)) : Zeros{Tv}(nspec, length(uproto))
    result = DiffResults.DiffResult(y, jac)
    # Bound dual width using ForwardDiff's chunk heuristic rather than the
    # highest species ID. Public callback arrays still use the full species layout.
    config = isnontrivial ?
        ForwardDiff.JacobianConfig(fwrap, y, uproto, ForwardDiff.Chunk(uproto)) : nothing
    return ResJacEvaluator(fwrap, config, result, y, geom, nspec, isnontrivial)
end

"""
$(TYPEDSIGNATURES)

Evaluate the callback and its local Jacobian at `u`, storing both in the
preallocated result object.
"""
function evaluate!(e::ResJacEvaluator, u)
    if e.isnontrivial
        ForwardDiff.jacobian!(e.result, e.fwrap, e.y, u, e.config)
    end
    return nothing
end

"""
$(TYPEDSIGNATURES)

Return the residual value stored in the evaluator's result object.
"""
res(e::ResJacEvaluator) = DiffResults.value(e.result)

"""
$(TYPEDSIGNATURES)

Return the local Jacobian stored in the evaluator's result object.
"""
jac(e::ResJacEvaluator) = DiffResults.jacobian(e.result)

"""
$(TYPEDSIGNATURES)

Return whether the wrapped callback is not the `nofunc` sentinel.
"""
isnontrivial(e::AbstractEvaluator) = e.isnontrivial

##########################################################

# "Generate" a flux function
function diffusion_flux(D::T) where {T}
    return (y, u, args...) -> y[1] = D(u[1, 1] + u[1, 2]) * (u[1, 1] - u[1, 2])
end

"""
     boundary_dirichlet!(y,u,bnode,ispec,ireg,val; penalty=bnode.Dirichlet)

Add a Dirichlet contribution for species `ispec` if the boundary-node region
matches `ireg`.

The residual contribution is `penalty * (u[ispec] - val)`. During
initialization, the primal value `value(val)` is cached in
`bnode.dirichlet_value[ispec]` so Dirichlet degrees of freedom can be
initialized consistently, including when `val` is a dual number.
"""
function boundary_dirichlet!(y, u, bnode::AbstractGeometryItem, ispec, ireg, val; penalty = bnode.Dirichlet)
    if bnode.region == ireg
        y[ispec] += penalty * (u[ispec] - val)
        # just for call during initialization, so we can convert from dual number
        bnode.dirichlet_value[ispec] = value(val)
    end
    return nothing
end

"""
     boundary_dirichlet!(y,u,bnode; species=1, region=bnode.region,
                         value=0, penalty=bnode.Dirichlet)

Keyword-argument version of `boundary_dirichlet!`.

`region` selects the boundary region and defaults to the region currently
being assembled (`bnode.region`), not to all regions. `value` is the
Dirichlet value and `penalty` the coefficient of the penalty term.
"""
function boundary_dirichlet!(y, u, bnode::AbstractGeometryItem; species = 1, region = bnode.region, value = 0, penalty = bnode.Dirichlet)
    return boundary_dirichlet!(y, u, bnode, species, region, value; penalty)
end

"""
       ramp(t; dt=(0,0.1), du=(0,0))

Piecewise-linear ramp for time-dependent boundary conditions.

Return `du[1]` before `dt[1]`, `du[2]` from `dt[2]` onward, and linearly
interpolate between these values inside `dt`. The default is a ramp from
0 to 0 over the interval `(0,0.1)`, i.e. the constant zero.
"""
function ramp(t; dt = (0, 0.1), du = (0, 0))
    (t, ubegin, uend, tbegin, tend) = promote(Float64(t), du[1], du[2], dt[1], dt[2])
    if t < tbegin
        return ubegin
    elseif t < tend
        return ubegin + (uend - ubegin) * (t - tbegin) / (tend - tbegin)
    else
        return uend
    end
end


"""
     boundary_neumann!(y,u,bnode,ispec,ireg,val)

Add a Neumann contribution for species `ispec` if the boundary-node region
matches `ireg`.

The contribution is `-val`, so `y[ispec] -= val`. The sign convention follows
the residual convention used by the boundary assembly.
"""
boundary_neumann!(y, u, bnode::AbstractGeometryItem, ispec, ireg, val) = bnode.region == ireg ? y[ispec] -= val : nothing

"""
     boundary_neumann!(y,u,bnode; species=1, region=bnode.region, value=0)

Keyword-argument version of `boundary_neumann!`.

`region` defaults to the region currently being assembled
(`bnode.region`).
"""
function boundary_neumann!(y, u, bnode::AbstractGeometryItem; species = 1, region = bnode.region, value = 0)
    return boundary_neumann!(y, u, bnode, species, region, value)
end


"""
     boundary_robin!(y,u,bnode,ispec,ireg,fac,val)

Add a Robin contribution for species `ispec` if the boundary-node region
matches `ireg`.

The residual contribution is `fac * u[ispec] - val`.
"""
boundary_robin!(y, u, bnode::AbstractGeometryItem, ispec, ireg, fac, val) = bnode.region == ireg ? y[ispec] += fac * u[ispec] - val : nothing

"""
     boundary_robin!(y,u,bnode; species=1, region=bnode.region,
                     factor=0, value=0)

Keyword-argument version of `boundary_robin!`.

`region` defaults to the region currently being assembled
(`bnode.region`).
"""
function boundary_robin!(y, u, bnode::AbstractGeometryItem; species = 1, region = bnode.region, factor = 0, value = 0)
    return boundary_robin!(y, u, bnode, species, region, factor, value)
end
