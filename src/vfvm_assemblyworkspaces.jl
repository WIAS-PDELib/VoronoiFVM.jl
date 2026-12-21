"""
$(TYPEDEF)

    NodeAssemblyWorkspace(system, Tv, data, part, hasparams=Val(system.num_parameters > 0))

Local buffers and callback evaluators for one bulk-node partition.

`UK` and `UKOld` retain the full species layout followed by the parameter tail.
Old storage needs a Jacobian evaluator only when parameter derivatives are requested.
Fields retain the names used by node assembly.

Each workspace belongs to one state and partition. Its buffers, geometry, and
AD preparations are reused, but callback values are recomputed on every assembly.

$(TYPEDFIELDS)
"""
struct NodeAssemblyWorkspace{
        Tv, G <: Node,
        SE <: ResEvaluator, RE <: ResJacEvaluator, STE <: ResJacEvaluator,
        OSTE <: AbstractEvaluator,
    }
    """Mutable bulk-node geometry passed to callbacks."""
    node::G
    """Current local species values followed by parameters."""
    UK::Vector{Tv}
    """Old-time species values followed by parameters."""
    UKOld::Vector{Tv}
    """Residual evaluator for the source callback."""
    src_evaluator::SE
    """Residual/Jacobian evaluator for the reaction callback."""
    rea_evaluator::RE
    """Residual/Jacobian evaluator for current storage."""
    stor_evaluator::STE
    """Value or value/Jacobian evaluator for old-time storage."""
    oldstor_evaluator::OSTE
end

"""
$(TYPEDEF)

    BoundaryNodeAssemblyWorkspace(system, Tv, data, part, hasparams=Val(system.num_parameters > 0))

Local buffers and callback evaluators for one boundary-node partition.

`UK` and `UKOld` use the same species-plus-parameter layout as
[`NodeAssemblyWorkspace`](@ref). Boundary geometry and evaluator fields retain
their names from boundary-node assembly.

$(TYPEDFIELDS)
"""
struct BoundaryNodeAssemblyWorkspace{
        Tv, G <: BNode,
        SE <: ResEvaluator, RE <: ResJacEvaluator, STE <: ResJacEvaluator,
        OSTE <: AbstractEvaluator,
    }
    """Mutable boundary-node geometry passed to callbacks."""
    bnode::G
    """Current local species values followed by parameters."""
    UK::Vector{Tv}
    """Old-time species values followed by parameters."""
    UKOld::Vector{Tv}
    """Residual evaluator for the boundary-source callback."""
    bsrc_evaluator::SE
    """Residual/Jacobian evaluator for the boundary-reaction callback."""
    brea_evaluator::RE
    """Residual/Jacobian evaluator for current boundary storage."""
    bstor_evaluator::STE
    """Value or value/Jacobian evaluator for old-time boundary storage."""
    oldbstor_evaluator::OSTE
end

"""
$(TYPEDEF)

    EdgeAssemblyWorkspace(system, Tv, data, part)

Local buffers and callback evaluators for one bulk-edge partition.

`UKL` contains both endpoint species blocks followed by the parameters.
All evaluators share this workspace's mutable [`Edge`](@ref) geometry, but
their residual buffers and AD preparations are independent.

$(TYPEDFIELDS)
"""
struct EdgeAssemblyWorkspace{
        Tv, G <: Edge, FE <: ResJacEvaluator, RE <: ResJacEvaluator,
        OE <: ResJacEvaluator,
    }
    """Mutable bulk-edge geometry passed to callbacks."""
    edge::G
    """Endpoint-one values, endpoint-two values, and the parameter tail."""
    UKL::Vector{Tv}
    """Residual/Jacobian evaluator for the bulk flux callback."""
    flux_evaluator::FE
    """Residual/Jacobian evaluator for the edge-reaction callback."""
    erea_evaluator::RE
    """Residual/Jacobian evaluator for the outflow-boundary callback."""
    outflow_evaluator::OE
end

"""
$(TYPEDEF)

    BoundaryEdgeAssemblyWorkspace(system, Tv, data, part)

Local buffers and the flux evaluator for one boundary-edge partition.

These workspaces are constructed only when a boundary-flux callback is present.
`UKL` uses the same two-endpoint-plus-parameter layout as
[`EdgeAssemblyWorkspace`](@ref), with [`BEdge`](@ref) geometry.

$(TYPEDFIELDS)
"""
struct BoundaryEdgeAssemblyWorkspace{Tv, G <: BEdge, FE <: ResJacEvaluator}
    """Mutable boundary-edge geometry passed to callbacks."""
    bedge::G
    """Endpoint-one values, endpoint-two values, and the parameter tail."""
    UKL::Vector{Tv}
    """Residual/Jacobian evaluator for the boundary-flux callback."""
    bflux_evaluator::FE
end

"""
$(TYPEDEF)

    AssemblyWorkspaces(system, Tv, data)

State-private collection of local assembly workspaces, indexed by partition.

Bulk and boundary partition counts may differ. No mutable local buffers,
geometry, or evaluator preparations are shared between the entries.
The constructor completes the system first. Uncached assembly uses the same
constructor without retaining its result between calls.

Physics callbacks, geometry, species/parameter layout, and partitioning must
remain fixed while these workspaces are reused. Changing data does not change
the assembly structure or rebuild preparations.

$(TYPEDFIELDS)
"""
struct AssemblyWorkspaces{
        N <: NodeAssemblyWorkspace, E <: EdgeAssemblyWorkspace,
        BN <: BoundaryNodeAssemblyWorkspace, BE,
    }
    """One bulk-node workspace per bulk assembly partition."""
    nodes::Vector{N}
    """One bulk-edge workspace per bulk assembly partition."""
    edges::Vector{E}
    """One boundary-node workspace per boundary assembly partition."""
    bnodes::Vector{BN}
    """Boundary-edge workspaces, or `nothing` when boundary flux is absent."""
    bedges::BE
end

# Keep the full species layout at each endpoint, followed by the parameter tail.
function _assembly_unknowns(system, ::Type{Tv}, nnodes) where {Tv}
    (; num_parameters) = system
    return zeros(Tv, nnodes * num_species(system) + num_parameters)
end

# Bulk and boundary nodes prepare the same kinds of callbacks, with different
# names and geometry. Keep parameter differentiation of old storage in one place.
function _node_evaluators(
        physics, data, UK, UKOld, node, ::Val{Boundary}, ::Val{HasParams}
    ) where {Boundary, HasParams}
    (; nspec) = node
    nspec = Int(nspec)
    source = Boundary ? :bsource : :source
    reaction = Boundary ? :breaction : :reaction
    storage = Boundary ? :bstorage : :storage
    return (
        ResEvaluator(physics, data, source, UK, node, nspec),
        ResJacEvaluator(physics, data, reaction, UK, node, nspec),
        ResJacEvaluator(physics, data, storage, UK, node, nspec),
        HasParams ?
            ResJacEvaluator(physics, data, storage, UKOld, node, nspec) :
            ResEvaluator(physics, data, storage, UKOld, node, nspec),
    )
end

function NodeAssemblyWorkspace(
        system, ::Type{Tv}, data, part, hasparams::Val = Val(system.num_parameters > 0)
    ) where {Tv}
    (; physics) = system
    UK = _assembly_unknowns(system, Tv, 1)
    UKOld = similar(UK)
    node = Node(system, 0.0, 0.0; partition = part)
    return NodeAssemblyWorkspace(
        node, UK, UKOld,
        _node_evaluators(physics, data, UK, UKOld, node, Val(false), hasparams)...,
    )
end

function BoundaryNodeAssemblyWorkspace(
        system, ::Type{Tv}, data, part, hasparams::Val = Val(system.num_parameters > 0)
    ) where {Tv}
    (; physics) = system
    UK = _assembly_unknowns(system, Tv, 1)
    UKOld = similar(UK)
    bnode = BNode(system, 0.0, 0.0; partition = part)
    return BoundaryNodeAssemblyWorkspace(
        bnode, UK, UKOld,
        _node_evaluators(physics, data, UK, UKOld, bnode, Val(true), hasparams)...,
    )
end

function EdgeAssemblyWorkspace(system, ::Type{Tv}, data, part) where {Tv}
    (; physics) = system
    nspec = num_species(system)
    UKL = _assembly_unknowns(system, Tv, 2)
    edge = Edge(system, 0.0, 0.0; partition = part)
    return EdgeAssemblyWorkspace(
        edge, UKL,
        ResJacEvaluator(physics, data, :flux, UKL, edge, nspec),
        ResJacEvaluator(physics, data, :edgereaction, UKL, edge, nspec),
        ResJacEvaluator(physics, data, :boutflow, UKL, edge, nspec),
    )
end

function BoundaryEdgeAssemblyWorkspace(system, ::Type{Tv}, data, part) where {Tv}
    (; physics) = system
    nspec = num_species(system)
    UKL = _assembly_unknowns(system, Tv, 2)
    bedge = BEdge(system, 0.0, 0.0; partition = part)
    return BoundaryEdgeAssemblyWorkspace(
        bedge, UKL, ResJacEvaluator(physics, data, :bflux, UKL, bedge, nspec)
    )
end

function AssemblyWorkspaces(system, ::Type{Tv}, data) where {Tv}
    _complete!(system)
    (; num_parameters, assembly_data, boundary_assembly_data, physics) = system
    (; bflux) = physics
    hasparams = Val(num_parameters > 0)
    nodes = [
        NodeAssemblyWorkspace(system, Tv, data, part, hasparams)
            for part in 1:num_partitions(assembly_data)
    ]
    edges = [
        EdgeAssemblyWorkspace(system, Tv, data, part)
            for part in 1:num_partitions(assembly_data)
    ]
    bnodes = [
        BoundaryNodeAssemblyWorkspace(system, Tv, data, part, hasparams)
            for part in 1:num_partitions(boundary_assembly_data)
    ]
    bedges = if bflux != nofunc
        [
            BoundaryEdgeAssemblyWorkspace(system, Tv, data, part)
                for part in 1:num_partitions(boundary_assembly_data)
        ]
    else
        nothing
    end
    return AssemblyWorkspaces(nodes, edges, bnodes, bedges)
end

# Reset per-call geometry state as a fresh constructor would. Grid references
# remain fixed for the workspace lifetime; per-item fields are filled by _fill!.
# In particular, legacy boundary scaling and outflow flags must not leak from a
# preceding assembly.
function _refresh_geometry!(item, time, λ)
    item.time = time
    item.embedparam = λ
    item.index = 0
    item.region = 0
    item.fac = 0.0
    return item
end

function _refresh_node!(node, UK, UKOld, time, λ, params)
    _refresh_geometry!(node, time, λ)
    (; nspec) = node
    @views UK[(nspec + 1):end] .= params
    @views UKOld[(nspec + 1):end] .= params
    if node isa BNode
        (; cellregions, dirichlet_value) = node
        node.ibface = 0
        node.ibnode = 0
        cellregions .= 0
        node.Dirichlet = Dirichlet(eltype(dirichlet_value))
        dirichlet_value .= 0
    else
        node.icell = 0
        node._idx = 0
    end
    return nothing
end

function _refresh_edge!(edge, UKL, time, λ, params)
    _refresh_geometry!(edge, time, λ)
    (; nspec, node) = edge
    @views UKL[(2 * nspec + 1):end] .= params
    node .= 0
    edge.icell = 0
    if edge isa Edge
        edge._idx = 0
        edge.outflownode = 0
    end
    return nothing
end

function _refresh_data!(data, evaluators...)
    foreach(evaluator -> evaluator.fwrap.data = data, evaluators)
    return nothing
end

function _refresh_workspace!(workspace::NodeAssemblyWorkspace, time, λ, params, data)
    (; node, UK, UKOld, src_evaluator, rea_evaluator, stor_evaluator, oldstor_evaluator) = workspace
    _refresh_data!(data, src_evaluator, rea_evaluator, stor_evaluator, oldstor_evaluator)
    return _refresh_node!(node, UK, UKOld, time, λ, params)
end

function _refresh_workspace!(workspace::BoundaryNodeAssemblyWorkspace, time, λ, params, data)
    (; bnode, UK, UKOld, bsrc_evaluator, brea_evaluator, bstor_evaluator, oldbstor_evaluator) = workspace
    _refresh_data!(data, bsrc_evaluator, brea_evaluator, bstor_evaluator, oldbstor_evaluator)
    return _refresh_node!(bnode, UK, UKOld, time, λ, params)
end

function _refresh_workspace!(workspace::EdgeAssemblyWorkspace, time, λ, params, data)
    (; edge, UKL, flux_evaluator, erea_evaluator, outflow_evaluator) = workspace
    _refresh_data!(data, flux_evaluator, erea_evaluator, outflow_evaluator)
    return _refresh_edge!(edge, UKL, time, λ, params)
end

function _refresh_workspace!(workspace::BoundaryEdgeAssemblyWorkspace, time, λ, params, data)
    (; bedge, UKL, bflux_evaluator) = workspace
    _refresh_data!(data, bflux_evaluator)
    return _refresh_edge!(bedge, UKL, time, λ, params)
end
