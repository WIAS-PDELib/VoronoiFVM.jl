"""
    time(edge_or_node)

Return actual simulation time stored in node or edge
"""
time(item::AbstractGeometryItem) = item.time

"""
    embedparam(edge_or_node)

Return embedding parameter stored in node or edge
"""
embedparam(item::AbstractGeometryItem) = item.embedparam

"""
    region(edge_or_node)

Return region number node or edge is belonging to
"""
region(item::AbstractGeometryItem) = item.region

"""
    partition(edge_or_node)

Return partition number node or edge is belonging to
"""
ExtendableGrids.partition(item::AbstractGeometryItem) = item.partition

"""
$(TYPEDEF)

  Abstract type for nodes.

  `node[idim]` gives the the corresponding coordinate.
  """
abstract type AbstractNode{Tc <: Number, Ti <: Integer} <: AbstractGeometryItem{Tc, Ti} end
Base.size(node::AbstractNode) = (size(node.coord)[1],)
Base.getindex(node::AbstractNode, idim) = @inbounds node.coord[idim, node.index]

"""
$(TYPEDEF)

Abstract type for data on nodes.
`u[ispec]` accesses value of species at this node.
"""
abstract type AbstractNodeData{Tv <: Number} <: AbstractVector{Tv} end
Base.size(u::AbstractNodeData) = (u.nspec,)
Base.getindex(u::AbstractNodeData, i) = @inbounds u.val[i]
Base.setindex!(f::AbstractNodeData, v, i) = @inbounds f.val[i] = v

"""
    DParameters{Tv}

Non-allocating view of the parameter block at the end of a callback work
vector.

`offset` is the number of unknown/RHS entries preceding the parameters, and
`val` is the shared work vector. The view has a column-shaped size
`(nparameters, 1)` for compatibility with callback conventions.
"""
struct DParameters{Tv <: Number} <: AbstractVector{Tv}
    val::Vector{Tv}
    offset::Int32
end

Base.size(p::DParameters) = (length(p.val) - p.offset, 1)
Base.getindex(p::DParameters, i) = @inbounds p.val[p.offset + i]

"""
    parameters(edge_or_node)

Return a non-allocating view of the parameters appended to a callback work
vector.

For node data, `u.nspec` unknown entries are skipped; for edge data, the two
endpoint blocks of `u.n1` entries are skipped. This layout allows callbacks to
be differentiated with respect to these parameters.
"""
function parameters(u::AbstractNodeData)
    return DParameters(u.val, u.nspec)
end

"""
$(TYPEDEF)

  Abstract type for edges

  `edge[idim,inode]` gives coordinate of node.
  """
abstract type AbstractEdge{Tv <: Number, Ti <: Integer} <: AbstractGeometryItem{Tv, Ti} end
Base.size(edge::AbstractEdge) = (size(edge.coord)[1], 2)
Base.getindex(edge::AbstractEdge, idim, inode) = @inbounds edge.coord[idim, edge.node[inode]]

"""
$(TYPEDEF)

Abstract type for data on edges.
`u[ispec,inode]` accesses value of species at corresponding node.
"""
abstract type AbstractEdgeData{Tv <: Number} <: AbstractMatrix{Tv} end
Base.size(u::AbstractEdgeData) = (u.n1, 2)
Base.getindex(u::AbstractEdgeData, i::Integer, j::Integer) = @inbounds u.val[(j - 1) * u.n1 + i]

function parameters(u::AbstractEdgeData)
    return DParameters(u.val, u.n1 + u.n1)
end

##################################################################
"""
$(TYPEDEF)

Reusable callback object holding local node information during assembly.

`Node(system,time,embedparam)` reads grid topology once and stores the current
time and embedding parameter exposed to physics callbacks. During assembly,
`_fill!` updates the index, region, form factor, and cell fields for each
visited node. `node[idim]` returns its coordinate, and `unknowns(node,u)` and
`rhs(node,f)` create callback views.

$(TYPEDFIELDS)
"""
mutable struct Node{Tc, Ti} <: AbstractNode{Tc, Ti}
    """
    Global index in the grid
    """
    index::Ti

    """
    Cell region of the currently assembled item
    """
    region::Ti

    """
    Assembly partition currently being processed
    """
    partition::Ti

    """
    Number of species slots in the system
    """
    nspec::Ti

    """
    Index of the cell from which the callback is invoked, when available
    """
    icell::Ti

    """
    Coordinate matrix shared with the grid
    """
    coord::Matrix{Tc}

    """
    Cell-to-node connectivity shared with the grid
    """
    cellnodes::Array{Ti, 2}

    """
    Cell-region number for each cell, shared with the grid
    """
    cellregions::Vector{Ti}

    """
    Current simulation time exposed to callbacks
    """
    time::Float64

    """
    Current embedding parameter exposed to callbacks
    """
    embedparam::Float64

    """
    Geometry form factor for the current item
    """
    fac::Float64

    """
    Local loop index reserved for assembly
    """
    _idx::Ti

    Node{Tc, Ti}(::Nothing) where {Tc, Ti} = new()

end

"""
    Node(system, time, embedparam; partition=1)

Create a reusable node callback object. `time` and `embedparam` are exposed
to physics callbacks, and `partition` identifies the assembly partition.
Grid topology is captured under the system's grid-access lock.
"""
function Node{Tc, Ti}(
        sys::AbstractSystem{Tv, Tc, Ti, Tm},
        time, embedparam;
        partition = 1
    ) where {Tv, Tc, Ti, Tm}
    node = Node{Tc, Ti}(nothing)
    lock(sys.gridaccesslock)
    try
        node.index = zero(Ti)
        node.region = 0
        node.partition = partition
        node.nspec = num_species(sys)
        node.icell = 0
        node.coord = sys.grid[Coordinates]
        node.cellnodes = sys.grid[CellNodes]
        node.cellregions = sys.grid[CellRegions]
        node.time = time
        node.embedparam = embedparam
        node.fac = 0.0
        node._idx = 0
    finally
        unlock(sys.gridaccesslock)
    end
    return node
end

function Node(sys::AbstractSystem{Tv, Tc, Ti, Tm}, time, embedparam; partition = 1) where {Tv, Tc, Ti, Tm}
    return Node{Tc, Ti}(sys, time, embedparam; partition)
end

Node(sys) = Node(sys, 0, 0)

"""
$(TYPEDEF)

View of the unknown values available to a node callback.

`val` is the shared work vector, `nspec` the number of active species, and
`geom` the `Node` currently being filled. `u[ispec]` reads species `ispec`;
`parameters(u)` accesses the trailing parameter block.
"""
struct NodeUnknowns{Tv, Tc, Ti} <: AbstractNodeData{Tv}
    val::Vector{Tv}
    nspec::Ti
    geom::Node{Tc, Ti}
end

@inline function unknowns(node::Node{Tc, Ti}, u::AbstractVector{Tv}) where {Tv, Tc, Ti}
    return NodeUnknowns{Tv, Tc, Ti}(u, node.nspec, node)
end

"""
$(TYPEDEF)

View of the residual/right-hand-side work vector available to a node callback.

`val` is shared with the caller, `nspec` is the number of active species, and
`geom` is the current `Node`. `f[ispec] = value` writes the residual
contribution of a species.
"""
struct NodeRHS{Tv, Tc, Ti} <: AbstractNodeData{Tv}
    val::Vector{Tv}
    nspec::Ti
    geom::Node{Tc, Ti}
end

@inline rhs(node::Node{Tc, Ti}, f::AbstractVector{Tv}) where {Tv, Tc, Ti} = NodeRHS{Tv, Tc, Ti}(f, node.nspec, node)

##################################################################
"""
$(TYPEDEF)

Reusable callback object holding local boundary-node information during
boundary assembly.

`BNode(system,time,embedparam)` stores grid topology, the current time, and
the embedding parameter. `_fill!` sets the boundary index, boundary region,
adjacent cell regions, and form factor for each visited boundary face.

$(TYPEDFIELDS)
"""
mutable struct BNode{Td, Tc, Ti} <: AbstractNode{Tc, Ti}
    """
    Global index in the grid
    """
    index::Ti

    """
    Boundary-face index from which the callback is invoked
    """
    ibface::Ti

    """
    Local node number within the boundary face
    """
    ibnode::Ti

    """
    Boundary region of the current boundary face
    """
    region::Ti

    """
    Assembly partition currently being processed
    """
    partition::Ti

    """
    Cell regions adjacent to the boundary face (zero if absent).
    Slot 1 is used by `q[bnode]` for discontinuous quantities.
    """
    cellregions::Vector{Ti}

    """
    Number of species slots in the system
    """
    nspec::Ti

    """
    Coordinate matrix shared with the grid
    """
    coord::Matrix{Tc}

    """
    Boundary-face-to-node connectivity shared with the grid.
    """
    bfacenodes::Array{Ti, 2}

    """
    Boundary-region number for each boundary face.
    """
    bfaceregions::Vector{Ti}

    """
    Cell-region number for each bulk cell.
    """
    allcellregions::Vector{Ti}

    """
    Boundary-face-to-adjacent-cell connectivity.
    """
    bfacecells::ExtendableGrids.Adjacency{Ti}

    """
    Default penalty used by `boundary_dirichlet!` during assembly.
    """
    Dirichlet::Td

    """
    Current simulation time exposed to callbacks
    """
    time::Float64

    """
    Current embedding parameter exposed to callbacks
    """
    embedparam::Float64

    """
    Per-species cache of Dirichlet values used when initializing
    Dirichlet degrees of freedom; `Inf` marks an unset value.
    """
    dirichlet_value::Vector{Td}

    """
    Boundary-face form factor for the current boundary node.
    """
    fac::Float64

    BNode{Td, Tc, Ti}(::Nothing) where {Td, Tc, Ti} = new()
end


"""
    BNode(system, time, embedparam; partition=1)

Create a reusable boundary-node callback object. `time` and `embedparam` are
exposed to physics callbacks, and `partition` identifies the assembly
partition.
"""
function BNode{Td, Tc, Ti}(
        sys::Ts, time, embedparam;
        partition = 1
    ) where {Td, Tc, Ti, Ts <: AbstractSystem}

    bnode = BNode{Td, Tc, Ti}(nothing)

    lock(sys.gridaccesslock)
    try
        bnode.index = 0
        bnode.ibface = 0
        bnode.ibnode = 0
        bnode.region = 0
        bnode.partition = partition
        bnode.cellregions = zeros(Ti, 2)
        bnode.nspec = num_species(sys)
        bnode.coord = sys.grid[Coordinates]
        bnode.bfacenodes = sys.grid[BFaceNodes]
        bnode.bfaceregions = sys.grid[BFaceRegions]
        bnode.allcellregions = sys.grid[CellRegions]
        bnode.bfacecells = sys.grid[BFaceCells]
        bnode.Dirichlet = Dirichlet(Td)
        bnode.time = time
        bnode.embedparam = embedparam
        bnode.dirichlet_value = zeros(Td, num_species(sys))
        bnode.fac = 0.0
    finally
        unlock(sys.gridaccesslock)
    end

    return bnode
end

# JF: We need to be able to distinguish bwetween dirichlet type and value type.
# So far we will use Tc for the dirichlet type instead of the valuetype.
function BNode(sys::AbstractSystem{Tv, Tc, Ti, Tm}, time, embedparam; partition = 1) where {Tv, Tc, Ti, Tm}
    return BNode{Tc, Tc, Ti}(sys, time, embedparam; partition)
end
BNode(sys) = BNode(sys, 0, 0)

"""
$(TYPEDEF)

Unknown-value view for a boundary-node callback. `val` is the shared work
vector, `nspec` the number of active species, and `geom` the current `BNode`.
"""
struct BNodeUnknowns{Tv, Td, Tc, Ti} <: AbstractNodeData{Tv}
    val::Vector{Tv}
    nspec::Ti
    geom::BNode{Td, Tc, Ti}
end

@inline function unknowns(bnode::BNode{Td, Tc, Ti}, u::AbstractVector{Tv}) where {Td, Tv, Tc, Ti}
    return BNodeUnknowns{Tv, Td, Tc, Ti}(u, bnode.nspec, bnode)
end

"""
$(TYPEDEF)

Residual view for a boundary-node callback. `val` is the shared work vector,
`nspec` the number of active species, and `geom` the current `BNode`.
"""
struct BNodeRHS{Tv, Td, Tc, Ti} <: AbstractNodeData{Tv}
    val::Vector{Tv}
    nspec::Ti
    geom::BNode{Td, Tc, Ti}
end

@inline function rhs(bnode::BNode{Td, Tc, Ti}, f::AbstractVector{Tv}) where {Td, Tv, Tc, Ti}
    return BNodeRHS{Tv, Td, Tc, Ti}(f, bnode.nspec, bnode)
end

##################################################################
"""
$(TYPEDEF)

Reusable callback object holding local bulk-edge information during
assembly.

`Edge(system,time,embedparam)` stores grid topology and the current time and
embedding parameter. `_fill!` updates the global edge index, endpoint node
indices, region, and form factor for each visited edge. `edge[idim,inode]`
returns a coordinate of endpoint `inode`.

$(TYPEDFIELDS)
"""
mutable struct Edge{Tc, Ti} <: AbstractEdge{Tc, Ti}
    """
    Global index in the grid
    """
    index::Ti

    """
    Global indices of the two edge endpoints.
    """
    node::Vector{Ti}

    """
    Cell region associated with the edge
    """
    region::Ti

    """
    Assembly partition currently being processed
    """
    partition::Ti

    """
    Number of species slots in the system
    """
    nspec::Ti

    """
    Index of the cell from which the callback is invoked, when available
    """
    icell::Ti

    """
    Coordinate matrix shared with the grid
    """
    coord::Matrix{Tc}

    """
    Cell-to-edge map when `has_celledges=true`, otherwise cell-to-node map.
    """
    cellx::Array{Ti, 2}
    """
    Global edge-to-node map when `has_celledges=true`, otherwise local
    edge-endpoint numbers.
    """
    edgenodes::Array{Ti, 2}
    """
    Cell-region number for each cell.
    """
    cellregions::Vector{Ti}
    """
    Whether `cellx` and `edgenodes` use global edge numbering.
    """
    has_celledges::Bool

    """
    Current simulation time exposed to callbacks
    """
    time::Float64

    """
    Current embedding parameter exposed to callbacks
    """
    embedparam::Float64

    """
    Geometry form factor for the current item
    """
    fac::Float64

    """
    Local loop index reserved for assembly
    """
    _idx::Ti

    """
    Sparse lookup of nodes on outflow boundary regions, or `nothing`.
    """
    outflownoderegions::Union{Nothing, SparseMatrixCSC{Bool, Int}}

    """
    Cached local outflow endpoint (1 or 2), as set by `outflownode!`.
    """
    outflownode::Int

    Edge{Tc, Ti}(::Nothing) where {Tc, Ti} = new()
end

Edge(sys) = Edge(sys, 0, 0)

"""
    Edge(system, time, embedparam; partition=1)

Create a reusable bulk-edge callback object. `time` and `embedparam` are
exposed to physics callbacks, and `partition` identifies the assembly
partition.
"""
function Edge(sys::AbstractSystem{Tv, Tc, Ti, Tm}, time, embedparam; partition = 1) where {Tv, Tc, Ti, Tm}
    edge = Edge{Tc, Ti}(nothing)

    lock(sys.gridaccesslock)
    try
        edge.index = 0
        edge.node = [0, 0]
        edge.region = 0
        edge.partition = partition
        edge.nspec = num_species(sys)
        edge.icell = 0
        edge.coord = sys.grid[Coordinates]
        geom = sys.grid[CellGeometries][1]
        # Two layouts are possible. With global cell edges, cellx
        # maps cells to global edges and edgenodes maps those edges to their
        # endpoints. Without them, cellx holds cell nodes and edgenodes holds
        # local edge-endpoint numbers, from which endpoints are reconstructed
        # for each cell.
        if haskey(sys.grid, CellEdges)
            edge.cellx = sys.grid[CellEdges]
            edge.edgenodes = sys.grid[EdgeNodes]
            edge.has_celledges = true
        else
            edge.cellx = sys.grid[CellNodes]
            edge.edgenodes = local_celledgenodes(geom)
            edge.has_celledges = false
        end
        edge.cellregions = sys.grid[CellRegions]
        edge.time = time
        edge.embedparam = embedparam
        edge.fac = 0
        edge.outflownode = 0
        edge._idx = 0
        edge.outflownoderegions = sys.outflownoderegions
    finally
        unlock(sys.gridaccesslock)
    end
    return edge
end

"""
$(TYPEDEF)

Unknown-value view for an edge callback.

The work vector `val` contains the values at endpoint 1, the values at
endpoint 2, and optionally parameters. `n1` is the number of species in each
endpoint block, and `geom` is the current `Edge`.
"""
struct EdgeUnknowns{Tv, Tc, Ti} <: AbstractEdgeData{Tv}
    val::Vector{Tv}
    n1::Ti
    geom::Edge{Tc, Ti}
end

@inline function unknowns(edge::Edge{Tc, Ti}, u::AbstractVector{Tv}) where {Tv, Tc, Ti}
    return EdgeUnknowns{Tv, Tc, Ti}(u, edge.nspec, edge)
end

"""
$(TYPEDEF)

Residual view for an edge callback. `val` is the shared work vector,
`nspec` the number of active species, and `geom` the current `Edge`.
"""
struct EdgeRHS{Tv, Tc, Ti} <: AbstractNodeData{Tv}
    val::Vector{Tv}
    nspec::Ti
    geom::Edge{Tc, Ti}
end

@inline rhs(edge::Edge{Tc, Ti}, f::AbstractVector{Tv}) where {Tv, Tc, Ti} = EdgeRHS{Tv, Tc, Ti}(f, edge.nspec, edge)

"""
    hasoutflownode(edge)

Check if one node of the edge is situated on a boundary region listed in `outflowboundaries`, see
  [`struct Physics`].
"""
hasoutflownode(edge) = isoutflownode(edge, 1) || isoutflownode(edge, 2)

"""
    isoutflownode(edge, inode)

Check if inode (1 or 2) is an outflow node.
"""
isoutflownode(edge, inode) = length(nzrange(edge.outflownoderegions, edge.node[inode])) > 0

"""
    isoutflownode(edge, inode, iregion)

Check if inode (1 or 2) is an outflow node on boundary region `iregion`.
"""
isoutflownode(edge, inode, iregion) = edge.outflownoderegions[iregion, edge.node[inode]]

"""
    outflownode(edge)

Return the cached local outflow endpoint (1 or 2), or 0 if it has not been
set. This accessor does not recompute the outflow test; use
[`outflownode!`](@ref) to update the cache.
"""
outflownode(edge) = edge.outflownode

"""
    outflownode!(edge)

Cache which local edge endpoint is an outflow node.

If endpoint 2 is an outflow node, store `2`; otherwise, if endpoint 1 is an
outflow node, store `1`. If neither is an outflow node, the old cached value
is left unchanged. If both are outflow nodes, the last assignment stores `2`;
use [`isoutflownode`](@ref) when both endpoints must be considered.
"""
function outflownode!(edge)
    isoutflownode(edge, 1) ? edge.outflownode = 1 : true
    return isoutflownode(edge, 2) ? edge.outflownode = 2 : true
end

##################################################################
"""
$(TYPEDEF)

Reusable callback object holding local boundary-edge information during
boundary assembly.

`BEdge(system,time,embedparam)` stores grid topology and the current time and
embedding parameter. `_fill!` updates the edge index, endpoints, boundary
region, and form factor for each visited boundary edge.

$(TYPEDFIELDS)
"""
mutable struct BEdge{Tc, Ti} <: AbstractEdge{Tc, Ti}
    """
    Global index in the grid
    """
    index::Ti

    """
    Global indices of the two edge endpoints.
    """
    node::Vector{Ti}

    """
    Cell region associated with the edge
    """
    region::Ti

    """
    Assembly partition currently being processed
    """
    partition::Ti

    """
    Number of species slots in the system
    """
    nspec::Ti

    """
    Index of the cell from which the callback is invoked, when available
    """
    icell::Ti

    """
    Coordinate matrix shared with the grid
    """
    coord::Matrix{Tc}

    """
    Boundary-edge-to-node connectivity shared with the grid.
    """
    bedgenodes::Array{Ti, 2}
    """
    Boundary-face-to-edge connectivity shared with the grid.
    """
    bfaceedges::Array{Ti, 2}
    """
    Boundary-region number for each boundary face.
    """
    bfaceregions::Vector{Ti}

    """
    Current simulation time exposed to callbacks
    """
    time::Float64

    """
    Current embedding parameter exposed to callbacks
    """
    embedparam::Float64

    """
    Boundary-edge form factor for the current boundary edge.
    """
    fac::Float64

    BEdge{Tc, Ti}(::Nothing) where {Tc, Ti} = new()
end

BEdge(sys) = BEdge(sys, 0, 0)

"""
    BEdge(system, time, embedparam; partition=1)

Create a reusable boundary-edge callback object. `time` and `embedparam` are
exposed to physics callbacks, and `partition` identifies the assembly
partition.
"""
function BEdge(sys::AbstractSystem{Tv, Tc, Ti, Tm}, time, embedparam; partition = 1) where {Tv, Tc, Ti, Tm}
    bedge = BEdge{Tc, Ti}(nothing)

    lock(sys.gridaccesslock)
    try
        bedge.index = 0
        bedge.node = [0, 0]
        bedge.region = 0
        bedge.partition = partition
        bedge.nspec = num_species(sys)
        bedge.icell = 0
        bedge.coord = sys.grid[Coordinates]

        bedge.bfaceedges = sys.grid[BFaceEdges]
        bedge.bedgenodes = sys.grid[BEdgeNodes]
        bedge.bfaceregions = sys.grid[BFaceRegions]
        bedge.time = time
        bedge.embedparam = embedparam
        bedge.fac = 0.0
    finally
        unlock(sys.gridaccesslock)
    end
    return bedge
end

"""
$(TYPEDEF)

Unknown-value view for a boundary-edge callback. `val` contains the two
endpoint blocks and optional parameters, `n1` is the species count per
endpoint, and `geom` is the current `BEdge`.
"""
struct BEdgeUnknowns{Tv, Tc, Ti} <: AbstractEdgeData{Tv}
    val::Vector{Tv}
    n1::Ti
    geom::BEdge{Tc, Ti}
end

@inline function unknowns(edge::BEdge{Tc, Ti}, u::AbstractVector{Tv}) where {Tv, Tc, Ti}
    return BEdgeUnknowns{Tv, Tc, Ti}(u, edge.nspec, edge)
end

"""
$(TYPEDEF)

Residual view for a boundary-edge callback. `val` is the shared work vector,
`nspec` the number of active species, and `geom` the current `BEdge`.
"""
struct BEdgeRHS{Tv, Tc, Ti} <: AbstractNodeData{Tv}
    val::Vector{Tv}
    nspec::Ti
    geom::BEdge{Tc, Ti}
end

@inline rhs(edge::BEdge{Tc, Ti}, f::AbstractVector{Tv}) where {Tv, Tc, Ti} = BEdgeRHS{Tv, Tc, Ti}(f, edge.nspec, edge)

##################################################################
"""
$(TYPEDSIGNATURES)

  Return number of species for edge
  """
@inline num_species(edge::AbstractEdge) = edge.nspec

##################################################################
"""
$(TYPEDSIGNATURES)

Calculate the Euclidean distance between the two edge endpoints.
"""
function meas(edge::AbstractEdge)
    l = 0.0
    for i in 1:size(edge.coord)[1]
        d = edge.coord[i, edge.node[1]] - edge.coord[i, edge.node[2]]
        l = l + d * d
    end
    return sqrt(l)
end

"""
    edgelength(edge)

Return the Euclidean distance between the edge endpoints. This is an alias
for [`meas`](@ref).
"""
edgelength(edge::AbstractEdge) = meas(edge)

"""
    project(edge, vector)

Return the dot product of `vector` with the oriented edge vector
`x[:,edge.node[2]] - x[:,edge.node[1]]`.

This is an unnormalized projection: no division by the edge length is
performed.
"""
function project(edge::Edge, vec)
    vh = zero(eltype(vec))
    for i in 1:size(edge.coord)[1]
        vh += (edge.coord[i, edge.node[2]] - edge.coord[i, edge.node[1]]) * vec[i]
    end
    return vh
end
