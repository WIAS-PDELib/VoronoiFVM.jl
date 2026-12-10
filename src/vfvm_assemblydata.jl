"""
    $(TYPEDEF)

Abstract supertype for the precomputed geometry and topology data used during
assembly.

Assembly comes in two flavors: cellwise loops iterate over cells and their
local stencils, while edgewise loops iterate over global nodes and edges.
Concrete subtypes store the form factors and partition ranges for these
loops. See also [`VoronoiFVM.System(grid;kwargs...)`](@ref).
"""
abstract type AbstractAssemblyData{Tv, Ti} end

"""
    $(TYPEDEF)

Assembly data for cellwise loops.

`nodefactors[inode,icell]` is the node form factor of local node `inode` in
cell `icell`; `edgefactors[iedge,icell]` is the corresponding edge form
factor. Thus the first dimension indexes the local stencil and the second
indexes cells. The same layout is used for boundary faces in the boundary
assembly data.

`pcolor_partitions` delimits the partition ranges of each color.
`partition_cells` delimits the contiguous cell range of each partition.

$(TYPEDFIELDS)
"""
struct CellwiseAssemblyData{Tv, Ti} <: AbstractAssemblyData{Tv, Ti}
    """
        Node form factors, indexed by local node and cell.
    """
    nodefactors::Array{Tv, 2}

    """
        Edge form factors, indexed by local edge and cell.
    """
    edgefactors::Array{Tv, 2}

    pcolor_partitions::Vector{Ti}
    partition_cells::Vector{Ti}
end

"""
    $(TYPEDEF)

Assembly data for edgewise loops.

`nodefactors[ireg,inode]` and `edgefactors[ireg,iedge]` store the form
factors for node `inode` and edge `iedge` in cell region `ireg`. The matrices
have size `(nregions, nnodes)` and `(nregions, nedges)`, respectively.

`pcolor_partitions` delimits the partition ranges of each color.
`partition_nodes` and `partition_edges` delimit the contiguous node and edge
ranges of each partition.

$(TYPEDFIELDS)
"""
struct EdgewiseAssemblyData{Tv, Ti} <: AbstractAssemblyData{Tv, Ti}
    """
        Node form factors, indexed by region and global node.
    """
    nodefactors::SparseMatrixCSC{Tv, Ti}

    """
        Edge form factors, indexed by region and global edge.
    """
    edgefactors::SparseMatrixCSC{Tv, Ti}

    pcolor_partitions::Vector{Ti}
    partition_nodes::Vector{Ti}
    partition_edges::Vector{Ti}
end

ExtendableGrids.num_pcolors(a::AbstractAssemblyData) = length(a.pcolor_partitions) - 1
ExtendableGrids.pcolors(a::AbstractAssemblyData) = 1:num_pcolors(a)
function ExtendableGrids.pcolor_partitions(a::AbstractAssemblyData, color)
    colpart = a.pcolor_partitions
    return @inbounds colpart[color]:(colpart[color + 1] - 1)
end

ExtendableGrids.num_partitions(a::AbstractAssemblyData) = length(a.partition_cells) - 1
ExtendableGrids.num_partitions(a::EdgewiseAssemblyData) = a.pcolor_partitions[end] - 1

"""
    nodebatch(assemblydata)
    nodebatch(assemblydata, ipart)

Return the outer iteration range for node assembly.

The one-argument form covers all nodes/cells. The two-argument form covers
the nodes (edgewise) or cells (cellwise) belonging to partition `ipart`.
"""
function nodebatch end

"""
    noderange(assemblydata, i)

Return the inner iteration range for node assembly.

For cellwise data this is the range of local nodes in cell `i`. For edgewise
data it is the range of sparse-column entries for global node `i`.
"""
function noderange end

"""
    edgebatch(assemblydata)
    edgebatch(assemblydata, ipart)

Return the outer iteration range for edge assembly.

The one-argument form covers all edges/cells. The two-argument form covers
the edges (edgewise) or cells (cellwise) belonging to partition `ipart`.
"""
function edgebatch end

"""
    edgerange(assemblydata, i)

Return the inner iteration range for edge assembly.

For cellwise data this is the range of local edges in cell `i`. For edgewise
data it is the range of sparse-column entries for global edge `i`.
"""
function edgerange end

nodebatch(asmdata::CellwiseAssemblyData{Tv, Ti}) where {Tv, Ti} = 1:size(asmdata.nodefactors, 2)
edgebatch(asmdata::CellwiseAssemblyData{Tv, Ti}) where {Tv, Ti} = 1:size(asmdata.edgefactors, 2)

function nodebatch(asmdata::CellwiseAssemblyData{Tv, Ti}, ipart) where {Tv, Ti}
    return asmdata.partition_cells[ipart]:(asmdata.partition_cells[ipart + 1] - 1)
end
function edgebatch(asmdata::CellwiseAssemblyData{Tv, Ti}, ipart) where {Tv, Ti}
    return asmdata.partition_cells[ipart]:(asmdata.partition_cells[ipart + 1] - 1)
end

nodebatch(asmdata::EdgewiseAssemblyData{Tv, Ti}) where {Tv, Ti} = 1:size(asmdata.nodefactors, 2)
edgebatch(asmdata::EdgewiseAssemblyData{Tv, Ti}) where {Tv, Ti} = 1:size(asmdata.edgefactors, 2)

function nodebatch(asmdata::EdgewiseAssemblyData{Tv, Ti}, ipart) where {Tv, Ti}
    return asmdata.partition_nodes[ipart]:(asmdata.partition_nodes[ipart + 1] - 1)
end
function edgebatch(asmdata::EdgewiseAssemblyData{Tv, Ti}, ipart) where {Tv, Ti}
    return asmdata.partition_edges[ipart]:(asmdata.partition_edges[ipart + 1] - 1)
end

noderange(asmdata::EdgewiseAssemblyData{Tv, Ti}, inode) where {Tv, Ti} = nzrange(asmdata.nodefactors, inode)
edgerange(asmdata::EdgewiseAssemblyData{Tv, Ti}, iedge) where {Tv, Ti} = nzrange(asmdata.edgefactors, iedge)

noderange(asmdata::CellwiseAssemblyData{Tv, Ti}, icell) where {Tv, Ti} = 1:size(asmdata.nodefactors, 1)
edgerange(asmdata::CellwiseAssemblyData{Tv, Ti}, icell) where {Tv, Ti} = 1:size(asmdata.edgefactors, 1)

"""
    $(SIGNATURES)

Fill a `Node` from cellwise assembly data.

`inode` is the local node number and `icell` the cell number. The method sets
the global node index, cell region, form factor, and cell index.
"""
function _fill!(
        node::Node,
        asmdata::CellwiseAssemblyData{Tv, Ti},
        inode,
        icell
    ) where {Tv, Ti}
    node.index = node.cellnodes[inode, icell]
    node.region = node.cellregions[icell]
    node.fac = asmdata.nodefactors[inode, icell]
    return node.icell = icell
end

"""
    $(SIGNATURES)

Fill a `BNode` from cellwise boundary assembly data.

`ibnode` is the local boundary-face node number and `ibface` the boundary-face
number. In addition to the boundary region and form factor, the adjacent bulk
cell regions are recorded.
"""
function _fill!(
        node::BNode,
        asmdata::CellwiseAssemblyData{Tv, Ti},
        ibnode,
        ibface
    ) where {Tv, Ti}
    node.ibface = ibface
    node.ibnode = ibnode
    node.region = node.bfaceregions[ibface]
    node.index = node.bfacenodes[ibnode, ibface]
    # A boundary face has at most two adjacent cell regions. Clear
    # both slots first so an absent neighbor remains zero; discontinuous
    # quantity accessors use slot 1 by default.
    node.cellregions[1] = 0
    node.cellregions[2] = 0
    for i in 1:num_targets(node.bfacecells, ibface)
        icell = node.bfacecells[i, ibface]
        node.cellregions[i] = node.allcellregions[icell]
    end
    return node.fac = asmdata.nodefactors[ibnode, ibface]
end

"""
    $(SIGNATURES)

Fill an `Edge` from cellwise assembly data.

`iedge` is the local edge number and `icell` the cell number. The orientation
is taken from the global edge description whenever the grid provides cell
edges, so the same physical edge is seen consistently from adjacent cells.
"""
function _fill!(
        edge::Edge,
        asmdata::CellwiseAssemblyData{Tv, Ti},
        iedge,
        icell
    ) where {Tv, Ti}
    if edge.has_celledges #  cellx==celledges, edgenodes==global_edgenodes
        # If we work with projections of fluxes onto edges,
        # we need to ensure that the edges are accessed with the
        # same orientation without regard of the orientation induced
        # by local cell numbering
        edge.index = edge.cellx[iedge, icell]
        edge.node[1] = edge.edgenodes[1, edge.index]
        edge.node[2] = edge.edgenodes[2, edge.index]
    else # cx==cellnodes, edgenodes== local_edgenodes
        edge.index = 0
        edge.node[1] = edge.cellx[edge.edgenodes[1, iedge], icell]
        edge.node[2] = edge.cellx[edge.edgenodes[2, iedge], icell]
    end
    edge.region = edge.cellregions[icell]
    edge.fac = asmdata.edgefactors[iedge, icell]
    return edge.icell = icell
end

"""
    $(SIGNATURES)

Fill a `BEdge` from cellwise boundary assembly data.

`ibedge` is the local boundary-face edge number and `ibface` the
boundary-face number.
"""
function _fill!(
        bedge::BEdge,
        asmdata::CellwiseAssemblyData{Tv, Ti},
        ibedge,
        ibface
    ) where {Tv, Ti}
    bedge.index = bedge.bfaceedges[ibedge, ibface]
    bedge.node[1] = bedge.bedgenodes[1, bedge.index]
    bedge.node[2] = bedge.bedgenodes[2, bedge.index]
    bedge.region = bedge.bfaceregions[ibface]
    bedge.icell = ibface
    return bedge.fac = asmdata.edgefactors[ibedge, ibface]
end

"""
    $(SIGNATURES)

Fill a `Node` from one entry of edgewise assembly data.

`k` indexes the sparse-column entry for global node `inode`. Because the
form-factor matrix is region-by-node, `rowval[k]` is the region and
`nzval[k]` its form factor.
"""
function _fill!(node::Node, asmdata::EdgewiseAssemblyData{Tv, Ti}, k, inode) where {Tv, Ti}
    node.index = inode
    node.region = asmdata.nodefactors.rowval[k]
    return node.fac = asmdata.nodefactors.nzval[k]
end

"""
    $(SIGNATURES)

Fill an `Edge` from one entry of edgewise assembly data.

`k` indexes the sparse-column entry for global edge `iedge`. As for nodes,
`rowval[k]` is the cell region and `nzval[k]` the edge form factor.
"""
function _fill!(edge::Edge, asmdata::EdgewiseAssemblyData{Tv, Ti}, k, iedge) where {Tv, Ti}
    edge.index = iedge
    edge.node[1] = edge.edgenodes[1, edge.index]
    edge.node[2] = edge.edgenodes[2, edge.index]
    edge.region = asmdata.edgefactors.rowval[k]
    return edge.fac = asmdata.edgefactors.nzval[k]
end

"""
$(SIGNATURES)

Assemble residual and jacobian for node functions. Parameters:

- `system`: System to be worked with
- `node`: node

- `asm_jac(idof,jdof,ispec,jspec)`: e.g.  assemble entry `ispec,jspec` of local jacobian into entry `idof,jdof` of global matrix
- `asm_param(K,ispec,iparam)` shall assemble parameter derivatives
"""
@inline function assemble_res_jac(
        node::Node,
        system::AbstractSystem,
        asm_res::R,
        asm_jac::J,
        asm_param::P
    ) where {R, J, P}
    K = node.index
    ireg = node.region
    # Bulk assembly can filter species by the current cell region. Boundary
    # nodes have no single bulk region, so their loops below instead use
    # node-based activity (isnodespecies).
    for idof in firstnodedof(system, K):lastnodedof(system, K)
        ispec = getspecies(system, idof)
        if isregionspecies(system, ispec, ireg) # it is not enough to know if the species are defined...
            asm_res(idof, ispec)
            for jdof in firstnodedof(system, K):lastnodedof(system, K)
                jspec = getspecies(system, jdof)
                if isregionspecies(system, jspec, ireg)
                    asm_jac(idof, jdof, ispec, jspec)
                end
            end
            for iparam in 1:(system.num_parameters)
                asm_param(K, ispec, iparam)
            end
        end
    end
    return
end

"""
$(SIGNATURES)

Assemble residual and jacobian for boundary node functions.
See [`assemble_res_jac`](@ref) for more explanations.
"""
@inline function assemble_res_jac(
        bnode::BNode,
        system::AbstractSystem,
        asm_res::R,
        asm_jac::J,
        asm_param::P
    ) where {R, J, P}
    K = bnode.index
    for idof in firstnodedof(system, K):lastnodedof(system, K)
        ispec = getspecies(system, idof)
        if isnodespecies(system, ispec, K)
            asm_res(idof, ispec)
            for jdof in firstnodedof(system, K):lastnodedof(system, K)
                jspec = getspecies(system, jdof)
                if isnodespecies(system, jspec, K)
                    asm_jac(idof, jdof, ispec, jspec)
                end
            end
            for iparam in 1:(system.num_parameters)
                asm_param(K, ispec, iparam)
            end
        end
    end
    return
end

"""
$(SIGNATURES)

Assemble residual for node functions.
See [`assemble_res_jac`](@ref) for more explanations.
"""
@inline function assemble_res(node::Node, system::AbstractSystem, asm_res::R) where {R}
    K = node.index
    ireg = node.region
    for idof in firstnodedof(system, K):lastnodedof(system, K)
        ispec = getspecies(system, idof)
        if isregionspecies(system, ispec, ireg)
            asm_res(idof, ispec)
        end
    end
    return
end

"""
$(SIGNATURES)

Assemble residual for boundary node functions.
See [`assemble_res_jac`](@ref) for more explanations.
"""
@inline function assemble_res(bnode::BNode, system::AbstractSystem, asm_res::R) where {R}
    K = bnode.index
    for idof in firstnodedof(system, K):lastnodedof(system, K)
        ispec = getspecies(system, idof)
        if isnodespecies(system, ispec, K)
            asm_res(idof, ispec)
        end
    end
    return
end

"""
$(SIGNATURES)

Assemble residual and jacobian for edge (flux) functions. Parameters:

- `system`: System to be worked with
- `edge`: edge
- `asm_res(idofK,idofL,ispec)`: e.g. assemble local ispec to global degrees of freedom in unknowns
- `asm_jac(idofK,jdofK,idofL,jdofL,ispec,jspec)`: e.g.  assemble entry `ispec,jspec` of local jacobian into entry four entries defined by `idofK` and `idofL` of global matrix
- `asm_param(K,L,ispec,iparam)` shall assemble parameter derivatives, where
  `K` and `L` are the global node indices of the edge endpoints.
"""
@inline function assemble_res_jac(
        edge::Edge,
        system::AbstractSystem,
        asm_res::R,
        asm_jac::J,
        asm_param::P
    ) where {R, J, P}
    K = edge.node[1]
    L = edge.node[2]
    ireg = edge.region
    for idofK in firstnodedof(system, K):lastnodedof(system, K)
        ispec = getspecies(system, idofK)
        if isregionspecies(system, ispec, ireg)
            idofL = getnodedof(system, ispec, L)
            if idofL > 0
                asm_res(idofK, idofL, ispec)
                for jdofK in firstnodedof(system, K):lastnodedof(system, K)
                    jspec = getspecies(system, jdofK)
                    if isregionspecies(system, jspec, ireg)
                        jdofL = getnodedof(system, jspec, L)
                        if jdofL > 0
                            asm_jac(idofK, jdofK, idofL, jdofL, ispec, jspec)
                        end
                    end
                end
                for iparam in 1:(system.num_parameters)
                    asm_param(K, L, ispec, iparam)
                end
            end
        end
    end
    return
end

"""
$(SIGNATURES)

Assemble residual for edge (flux) functions.
See [`assemble_res_jac`](@ref) for more explanations.
"""
@inline function assemble_res(edge::Edge, system::AbstractSystem, asm_res::R) where {R}
    K = edge.node[1]
    L = edge.node[2]
    ireg = edge.region

    for idofK in firstnodedof(system, K):lastnodedof(system, K)
        ispec = getspecies(system, idofK)
        if isregionspecies(system, ispec, ireg)
            idofL = getnodedof(system, ispec, L)
            if idofL > 0
                asm_res(idofK, idofL, ispec)
            end
        end
    end
    return
end

"""
$(SIGNATURES)

Assemble residual and jacobian for boundary edge (flux) functions.
See [`assemble_res_jac`](@ref) for more explanations.
"""
@inline function assemble_res_jac(
        bedge::BEdge,
        system::AbstractSystem,
        asm_res::R,
        asm_jac::J,
        asm_param::P
    ) where {R, J, P}
    K = bedge.node[1]
    L = bedge.node[2]
    for idofK in firstnodedof(system, K):lastnodedof(system, K)
        ispec = getspecies(system, idofK)
        if isnodespecies(system, ispec, K)
            idofL = getnodedof(system, ispec, L)
            if idofL > 0
                asm_res(idofK, idofL, ispec)

                for jdofK in firstnodedof(system, K):lastnodedof(system, K)
                    jspec = getspecies(system, jdofK)
                    if isnodespecies(system, jspec, K)
                        jdofL = getnodedof(system, jspec, L)
                        if jdofL > 0
                            asm_jac(idofK, jdofK, idofL, jdofL, ispec, jspec)
                        end
                    end
                end
                for iparam in 1:(system.num_parameters)
                    asm_param(K, L, ispec, iparam)
                end
            end
        end
    end
    return
end

"""
$(SIGNATURES)

Assemble residual for boundary edge (flux) functions.
See [`assemble_res_jac`](@ref) for more explanations.
"""
@inline function assemble_res(bedge::BEdge, system::AbstractSystem, asm_res::R) where {R}
    K = bedge.node[1]
    L = bedge.node[2]
    for idofK in firstnodedof(system, K):lastnodedof(system, K)
        ispec = getspecies(system, idofK)
        if isnodespecies(system, ispec, K)
            idofL = getnodedof(system, ispec, L)
            if idofL > 0
                asm_res(idofK, idofL, ispec)
            end
        end
    end
    return
end
