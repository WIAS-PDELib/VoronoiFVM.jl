"""
$(TYPEDEF)

Finite-volume system data: grid, physics, species/DOF bookkeeping, assembly
structures, and solver metadata.

Subtype of [`AbstractSystem`](@ref). `TSpecMat` is the dense or sparse matrix
type used for species and degree-of-freedom maps; the remaining type
parameters are described at [`AbstractSystem`](@ref).

$(TYPEDFIELDS)
"""
mutable struct System{Tv, Tc, Ti, Tm, TSpecMat <: AbstractMatrix} <: AbstractSystem{Tv, Tc, Ti, Tm}
    """
    Computational grid.
    """
    grid::ExtendableGrid{Tc, Ti}

    """
    Physics callbacks and user data.
    """
    physics::Physics

    """
    Boundary-condition values, `nspec × nbfaceregions`.
    """
    boundary_values::Array{Tv, 2}

    """
    Boundary-condition factors, `nspec × nbfaceregions`. A value of
    `Dirichlet(Tv)` marks a Dirichlet condition.
    """
    boundary_factors::Array{Tv, 2}

    """
    Species enabled in each bulk cell region, `nspec × ncellregions`.
    """
    region_species::TSpecMat

    """
    Species enabled in each boundary region, `nspec × nbfaceregions`.
    """
    bregion_species::TSpecMat

    """
    DOF numbering/activity map, `nspec × nnodes`. Dense systems store a
    global DOF number; sparse systems store only active DOFs.
    """
    node_dof::TSpecMat

    """
    Matrix storage selector: `:sparse`, `:banded`, `:tridiagonal`, or
    `:auto` (resolved when a `SystemState` is created).
    """
    matrixtype::Symbol

    """
    True if every species is active at every node, so no dummy dense DOFs
    need special handling.
    """
    species_homogeneous::Bool

    """
    Number of quantities defined on system
    """
    num_quantities::Ti

    """
    Number of parameters the system depends on.
    """
    num_parameters::Ti

    """
    Precomputed form factors for bulk  assembly
    """
    assembly_data::Union{Nothing, AbstractAssemblyData{Tc, Ti}}

    """
    Precomputed form factors for boundary assembly
    """
    boundary_assembly_data::AbstractAssemblyData{Tc, Ti}

    """
    Assembly strategy: `:edgewise` or `:cellwise`.
    """
    assembly_type::Symbol

    """
    If true, solve with a single linear Newton step.
    """
    is_linear::Bool

    """
    Outflow nodes with their region numbers.
    """
    outflownoderegions::Union{SparseMatrixCSC{Bool, Int}, Nothing}

    """
    Sparse matrix colors etc. for generic operator handling
    """
    generic_matrix_prep

    """
    Sparsity detector backend
    """
    generic_matrix_backend

    """
    Has the system been completed (species information compiled)?
    """
    is_complete::Bool

    """
    Reentrant lock used when accessing grid data from parallel assembly
    regions.
    """
    gridaccesslock::Base.ReentrantLock

    System{Tv, Tc, Ti, Tm, TSpecMat}() where {Tv, Tc, Ti, Tm, TSpecMat} = new()
end


"""
    const DenseSystem

Type alias for system with dense matrix based species management

"""
const DenseSystem = System{Tv, Tc, Ti, Tm, Matrix{Ti}} where {Tv, Tc, Ti, Tm}

isdensesystem(s::System{Tv, Tc, Ti, Tm, TSpecMat}) where {Tv, Tc, Ti, Tm, TSpecMat} = TSpecMat <: Matrix

"""
    const SparseSystem

Type alias for system with sparse matrix based species management

"""
const SparseSystem = System{Tv, Tc, Ti, Tm, SparseMatrixCSC{Ti, Ti}} where {Tv, Tc, Ti, Tm}

##################################################################
"""
````
System(grid; kwargs...)
````
    
Create a finite-volume system on `grid` and return a
[`VoronoiFVM.System`](@ref) holding its grid, physics, species bookkeeping,
and assembly data.

Parameters:

- `grid`: 1D, 2D, or 3D computational grid of type
  [`ExtendableGrids.ExtendableGrid`](@extref).

Keyword arguments:
- `valuetype`: element type of unknown values. Default: `coord_type(grid)`.
- `indextype`: integer type used for grid indices. Default:
  `index_type(grid)`.
- `matrixindextype`: integer type for sparse matrix indices. Default:
  `Int64`.
- `species`: species index or vector of indices to enable in all cell regions.
  If empty, species must be added later with [`enable_species!`](@ref).
- `unknown_storage`: string or symbol selecting the solution storage.
    Default: `:dense`.
    Information on species distribution is kept in sparse or dense
    matrices matrices and, correspondingly, the  solution array is of type
    SparseSolutionArray  or matrix,  respectively. In  the case  of sparse
    unknown storage,  the system matrix  handles exactly those  degrees of
    freedom which correspond to unknowns.  However, handling of the sparse
    matrix  structures  for  the   bookkeeping  of  the  unknowns  creates
    overhead.
     - `:dense` :  solution vector is an  `nspecies` x `nnodes`  dense matrix
     - `:sparse` :  solution vector is an `nspecies` x `nnodes`  sparse matrix
- `is_linear`: if true, solve with one linear Newton step instead of
  nonlinear iteration.
- `assembly`: either `:cellwise` (default) or `:edgewise`. This determines
  how the assembly loop is organized.
   `:cellwise` means that the outer loop goes over grid cells (triangles, tetrahedra), and contributions to
   edge fluxes and node reactions are calculated for each cell. As a consequence, e.g. im 2D for all interior
   edges, flux functions are called twice, once for each adjacent cell. Especially in 3D, this becomes a significant
   overhead. With `:edgewise`, geometry factors of these edges are pre-assembled, and the outer assembly loops
   go over all grid edges resp. nodes, still with separate calls if neighboring cells belong to different regions.
!!! note
    It is planned to make `:edgewise` the default in a later version.

Physics keyword arguments:
- `flux`: Function.     Flux between neighboring control volumes: `flux(f,u,edge)` or `flux(f,u,edge,data)`
    should return in `f[i]` the flux of species i along the edge joining circumcenters
    of neighboring control volumes.  For species i,`u[i,1]` and `u[i,2]` contain the unknown values at the corresponding ends of the edge.
- `storage`: Function.  Storage term (term under time derivative): `storage(f,u,node)` or `storage(f,u,node,data)` 
    It should return in `f[i]` the storage term for the i-th equation. `u[i]` contains the value of
    the i-th unknown.
- `reaction`:  Function. Reaction term:  `reaction(f,u,node)` or `reaction(f,u,node,data)` 
    It should return in `f[i]` the reaction term for the i-th equation. `u[i]` contains the value of
    the i-th unknown.
- `edgereaction`:  Function. Edge reeaction term:  `edgereaction(f,u,edge)` or `edgereaction(f,u,edge,data)` 
    It should return in `f[i]` the reaction term for the i-th equation.  For species i,`u[i,1]` and `u[i,2]` contain the unknown values at the corresponding ends of the edge.
- `source`:  Function. Source term: `source(f,node)` or `source(f,node,data)`.
    It should return the in `f[i]` the value of the source term for the i-th equation.
- `bflux`:  Function. Flux between neighboring control volumes on the boundary
- `breaction` Function.  Boundary reaction term:  `breaction(f,u,node)` or `breaction(f,u,node,data)` 
    Similar to reaction, but restricted to the inner or outer boundaries.
- `bcondition` Function. Alias for `breaction`.
- `bsource`: Function. Boundary source term: `bsource(f,node)` or `bsource(f,node,data)`.
    It should return in `f[i]` the value of the source term for the i-th equation.
- `bstorage`: Function.  Boundary storage term: `bstorage(f,u,node)` or `bstorage(f,u,node,data)` 
    Similar to storage, but restricted to the inner or outer boundaries.
- `generic_operator`: Function. Generic operator acting on the full solution
  vector. Its preferred form is `generic_operator(f,u,sys,data)` (the
  three-argument form is deprecated). Sparsity is detected automatically
  unless `generic_operator_sparsity` is given.
- `generic_operator_sparsity`: Function returning the sparsity pattern of
  `generic_operator`.
- `nparams`: number of parameters the system depends on, with respect to
  which derivatives are obtained.
-  `data`:  User data (parameters).
    This allows to pass various parameters to the callback functions. If `data` is given, all callback functions
    should accept a last `data` argument. Otherwise, no data are passed explicitly, and constitutive callbacks can
    take parameters from the closure where the function is defined.
- `matrixtype`: `:sparse`, `:tridiagonal`, `:banded`, or `:auto`. Default:
  `:sparse`. `:auto` chooses a format from the storage type, space dimension,
  and number of species when the state is created.

All other keywords are forwarded to [`Physics`](@ref). In particular,
`bcondition` is accepted as an alias for `breaction`, and `generic` and
`generic_sparsity` remain aliases for the documented generic-operator keywords.
Unsupported physics keywords emit a warning.
"""
function System(
        grid::ExtendableGrid;
        valuetype = coord_type(grid),
        indextype = index_type(grid),
        species = Int[],
        assembly = :cellwise,
        unknown_storage = :dense,
        matrixindextype = Int64,
        matrixtype = :sparse,
        is_linear = false,
        nparams = 0,
        kwargs...
    )
    Tv = valuetype
    Tc = coord_type(grid)
    Ti = indextype
    Tm = matrixindextype

    if Symbol(unknown_storage) == :dense
        system = System{Tv, Tc, Ti, Tm, Matrix{Ti}}()
    elseif Symbol(unknown_storage) == :sparse
        system = System{Tv, Tc, Ti, Tm, SparseMatrixCSC{Ti, Ti}}()
    else
        throw("specify either unknown_storage=:dense  or unknown_storage=:sparse")
    end

    maxspec = 0
    system.grid = grid
    system.region_species = spzeros(Ti, Int16, maxspec, num_cellregions(grid))
    system.bregion_species = spzeros(Ti, Int16, maxspec, num_bfaceregions(grid))
    system.node_dof = spzeros(Ti, Tm, maxspec, num_nodes(grid))
    system.boundary_values = zeros(Tv, maxspec, num_bfaceregions(grid))
    system.boundary_factors = zeros(Tv, maxspec, num_bfaceregions(grid))
    system.species_homogeneous = false
    system.assembly_type = assembly
    system.num_quantities = 0
    system.matrixtype = matrixtype
    system.outflownoderegions = nothing
    system.assembly_data = nothing
    system.num_parameters = nparams
    system.is_linear = is_linear
    system.is_complete = false
    physics!(system; kwargs...)
    enable_species!(system; species)
    system.gridaccesslock = Base.ReentrantLock()
    return system
end

"""
````
System(X; kwargs...)
````
Create an [1D grid from vector X](https://WIAS-PDELib.github.io/ExtendableGrids.jl/stable/gridconstructors/) and call  [`VoronoiFVM.System(grid::ExtendableGrid; kwargs...)`](@ref).
"""
System(X::AbstractVector; kwargs...) = System(simplexgrid(X); kwargs...)

"""
````
System(X,Y; kwargs...)
````
Create a [2D grid from vectors X,Y ](https://WIAS-PDELib.github.io/ExtendableGrids.jl/stable/gridconstructors/) and call  [`VoronoiFVM.System(grid::ExtendableGrid; kwargs...)`](@ref).
"""
System(X::AbstractVector, Y::AbstractVector; kwargs...) = System(simplexgrid(X, Y); kwargs...)

"""
````
System(X,Y, Z; kwargs...)
````
Create a [3D grid from vectors X,Y,Z ](https://WIAS-PDELib.github.io/ExtendableGrids.jl/stable/gridconstructors/) and call  [`VoronoiFVM.System(grid::ExtendableGrid; kwargs...)`](@ref).
"""
System(X::AbstractVector, Y::AbstractVector, Z::AbstractVector; kwargs...) = System(simplexgrid(X, Y, Z); kwargs...)

"""
    physics!(system, physics)

Replace the system's physics record and return the system.
"""
function physics!(system, physics)
    system.physics = physics
    return system
end

"""
    physics!(system; kwargs...)

Build a [`Physics`](@ref) record from keyword arguments and install it in the
system.

`bcondition` is accepted as an alias for `breaction`. A vector or matrix
`source` is converted into a nodal source callback indexed by node number.
The system is returned.
"""
function physics!(system; kwargs...)
    kwdict = Dict(kwargs)

    if haskey(kwdict, :bcondition)
        if haskey(kwdict, :breaction)
            error("specify either bcondition or breaction")
        end
        kwdict[:breaction] = kwdict[:bcondition]
        delete!(kwdict, :bcondition)
    end

    if haskey(kwdict, :source) && isa(kwdict[:source], AbstractArray)
        src = kwdict[:source]
        if isa(src, AbstractVector)
            kwdict[:source] = (y, node, args...) -> @views y[1] = src[node.index]
        else
            kwdict[:source] = (y, node, args...) -> @views y .= src[:, node.index]
        end
    end

    return physics!(system, Physics(; kwdict...))
end

##################################################################

# Sentinel boundary factor marking a Dirichlet condition. Rational variants
# use a smaller exact penalty because 1e30 is not representable as a rational
# literal of the corresponding type.
Dirichlet(::Type{Tv}) where {Tv} = 1.0e30

Dirichlet(::Type{Rational{Ti}}) where {Ti} = 1 // 10000

Dirichlet(::Type{Rational{BigInt}}) = 1 // 10000000000

#################################################################

"""
    addzrows(matrix, maxrow)

Return `matrix` with `maxrow` rows, padding with zeros if necessary.

If `matrix` already has at least `maxrow` rows, it is returned unchanged.
The sparse method reuses the existing column pointers, row indices, and
nonzero values.
"""
function addzrows(matrix::Matrix, maxrow)
    nrow, ncol = size(matrix)
    if maxrow <= nrow
        return matrix
    end
    newmatrix = zeros(eltype(matrix), maxrow, ncol)
    for icol in 1:ncol
        for irow in 1:nrow
            newmatrix[irow, icol] = matrix[irow, icol]
        end
    end
    return newmatrix
end

function addzrows(matrix::SparseMatrixCSC, maxrow)
    nrow, ncol = size(matrix)
    if maxrow <= nrow
        return matrix
    end
    return SparseMatrixCSC(maxrow, matrix.n, matrix.colptr, matrix.rowval, matrix.nzval)
end

"""
     increase_num_species!(system, maxspec)

Grow species- and boundary-related matrices to accommodate `maxspec`
species, filling new rows with zeros.

Species must be added before the first solver run; attempting to grow a
system which already has an assembled matrix is an error.
"""
function increase_num_species!(system, maxspec)
    if maxspec <= num_species(system)
        return
    end

    if isdefined(system, :matrix)
        error("Unable to increase number of species to $(maxspec).\nPlease add species before first solver run.")
    end

    system.region_species = addzrows(system.region_species, maxspec)
    system.bregion_species = addzrows(system.bregion_species, maxspec)
    system.node_dof = addzrows(system.node_dof, maxspec)
    system.boundary_values = addzrows(system.boundary_values, maxspec)
    return system.boundary_factors = addzrows(system.boundary_factors, maxspec)
end

##################################################################
"""
````
is_boundary_species(AbstractSystem, ispec) -> Bool
````

Return `true` if species `ispec` is enabled in at least one boundary region.
"""
function is_boundary_species(system::AbstractSystem, ispec)
    isbspec = false
    for ibreg in 1:num_bfaceregions(system.grid)
        if system.bregion_species[ispec, ibreg] > 0
            isbspec = true
        end
    end
    return isbspec
end

##################################################################
"""
````
is_bulk_species(AbstractSystem, ispec) -> Bool
````

Return `true` if species `ispec` is enabled in at least one bulk cell region.
"""
function is_bulk_species(system::AbstractSystem, ispec)
    isrspec = false
    for ixreg in 1:num_cellregions(system.grid)
        if system.region_species[ispec, ixreg] > 0
            isrspec = true
        end
    end
    return isrspec
end

##################################################################
"""
````
enable_species!(system,ispec,regions)
````

Add species `ispec` to the bulk regions listed in `regions`.

Bulk and boundary species must use distinct species numbers. The active
nodes of the species are marked in `node_dof`. Once a species has been added,
it cannot be removed.
"""
function enable_species!(system::AbstractSystem, ispec::Integer, regions::AbstractVector)
    grid = system.grid
    increase_num_species!(system, ispec)

    if is_boundary_species(system, ispec)
        throw(DomainError(ispec, "Species is already boundary species"))
    end
    cellregions = grid[CellRegions]
    cellnodes = grid[CellNodes]
    for i in eachindex(regions)
        ireg = regions[i]
        system.region_species[ispec, ireg] = ispec
        for icell in 1:num_cells(system.grid)
            if cellregions[icell] == ireg
                for iloc in 1:num_targets(cellnodes, icell)
                    iglob = cellnodes[iloc, icell]
                    system.node_dof[ispec, iglob] = ispec
                end
            end
        end
    end
    return
end

"""
````
enable_species!(system; kwargs...)
````

Keyword arguments:
- `species`: species index or vector of indices to add.
- `regions`: vector of cell regions in which to enable them. If `nothing`,
  all cell regions are used.

The system is returned. Once a species has been added, it cannot be removed.
"""
function enable_species!(sys::AbstractSystem; species = nothing, regions = nothing)
    if regions == nothing
        regions = collect(1:num_cellregions(sys.grid))
    end

    if isa(species, Number)
        species = [species]
    end

    for ispec in species
        enable_species!(sys, ispec, regions)
    end
    return sys
end

##################################################################
"""
````
enable_boundary_species!(system,ispec,regions)
````

Add species `ispec` to the boundary regions listed in `bregions`.

Bulk and boundary species must use distinct species numbers. The nodes of
the selected boundary faces are marked in `node_dof`. Once a species has
been added, it cannot be removed.
"""
function enable_boundary_species!(system::AbstractSystem, ispec::Integer, bregions::AbstractVector)
    grid = system.grid
    increase_num_species!(system, ispec)

    if is_bulk_species(system, ispec)
        throw(DomainError(ispec, "Species is already bulk species"))
    end
    bfaceregions = grid[BFaceRegions]
    bfacenodes = grid[BFaceNodes]

    for i in eachindex(bregions)
        ireg = bregions[i]
        system.bregion_species[ispec, ireg] = ispec
        for ibface in 1:num_bfaces(system.grid)
            if bfaceregions[ibface] == ireg
                for iloc in 1:size(bfacenodes, 1)
                    iglob = bfacenodes[iloc, ibface]
                    system.node_dof[ispec, iglob] = ispec
                end
            end
        end
    end
    return
end

"""
    const sysmutatelock

Reentrant lock to safeguard mutating methods [`_complete!`](@ref) and [`update_grid!`](@ref).
"""
const sysmutatelock = ReentrantLock()

"""
    _complete!(system)

Finalize a system before assembly and return the system.

This rebuilds grid-dependent assembly data, checks that at least one species
is active, determines whether species are homogeneous across nodes, and
prepares the sparsity pattern of a generic operator if present. The global
mutation lock makes this safe to call from parallel assembly contexts.
"""
function _complete!(system::AbstractSystem{Tv, Tc, Ti, Tm}) where {Tv, Tc, Ti, Tm}
    if system.is_complete
        return
    end
    lock(sysmutatelock)

    update_grid!(system)

    try
        system.species_homogeneous = true
        species_added = false
        for inode in 1:size(system.node_dof, 2)
            for ispec in 1:size(system.node_dof, 1)
                if system.node_dof[ispec, inode] == ispec
                    species_added = true
                else
                    system.species_homogeneous = false
                end
            end
        end

        if (!species_added)
            error("No species enabled.\n Call enable_species(system,species_number, list_of_regions) at least once.")
        end

        nspec = size(system.node_dof, 1)
        n = num_dof(system)

        if has_generic_operator(system)
            if has_generic_operator_sparsity(system)
                sparsity = system.physics.generic_operator_sparsity(system)
                system.generic_matrix_backend = AutoSparse(
                    AutoForwardDiff();
                    sparsity_detector = KnownJacobianSparsityDetector(sparsity),
                    coloring_algorithm = GreedyColoringAlgorithm()
                )
            else
                system.generic_matrix_backend = AutoSparse(
                    AutoForwardDiff();
                    sparsity_detector = TracerSparsityDetector(),
                    coloring_algorithm = GreedyColoringAlgorithm()
                )
            end
            input = rand(num_dof(system))
            output = similar(input)
            if applicable(system.physics.generic_operator, output, input, system)
                @warn "use of `generic_operator(f,u,system)` is deprecated, use  `generic_operator(f,u,system, data)` instead"
            end
            tdetect = @elapsed begin
                system.generic_matrix_prep = prepare_jacobian(
                    applicable(system.physics.generic_operator, output, input, system, system.physics.data) ?
                        (f, u) -> system.physics.generic_operator(f, u, system, system.physics.data) :
                        (f, u) -> system.physics.generic_operator(f, u, system),
                    output,
                    system.generic_matrix_backend,
                    input;
                    strict = Val(false)
                )
            end
            _info("Sparsity preparation for generic operator: $(tdetect) s")
        end
    finally
        unlock(sysmutatelock)
    end

    return system.is_complete = true
end


"""
````
update_grid!(system; grid=system.grid)
````

Recompute form factors and assembly topology after the grid has changed, for
example after scaling coordinates.

The `grid` keyword can replace the system's grid. Outflow-node tables are
rebuilt from `physics.outflowboundaries`. A global mutation lock is held while
the assembly data are updated.
"""
function update_grid!(system::AbstractSystem; grid = system.grid)
    lock(sysmutatelock)
    return try
        system.assembly_type == :cellwise ? update_grid_cellwise!(system, grid) : update_grid_edgewise!(system, grid)

        if length(system.physics.outflowboundaries) > 0
            bfacenodes = system.grid[BFaceNodes]
            bfaceregions = system.grid[BFaceRegions]
            outflownoderegions = ExtendableSparseMatrix{Bool, Int}(
                num_bfaceregions(system.grid),
                num_nodes(system.grid)
            )
            for ibface in 1:num_bfaces(system.grid)
                for ibn in 1:dim_space(system.grid)
                    if bfaceregions[ibface] ∈ system.physics.outflowboundaries
                        outflownoderegions[bfaceregions[ibface], bfacenodes[ibn, ibface]] = true
                    end
                end
            end
            system.outflownoderegions = SparseMatrixCSC(outflownoderegions)
        end
    finally
        unlock(sysmutatelock)
    end
end


"""
    update_grid_cellwise!(system, grid)

Recompute the cellwise bulk and boundary assembly data for `grid`.

This fills the local node and edge form factors for every cell and boundary
face. The resulting `CellwiseAssemblyData` are stored in the system.
"""
function update_grid_cellwise!(system::AbstractSystem{Tv, Tc, Ti, Tm}, grid) where {Tv, Tc, Ti, Tm}
    geom = grid[CellGeometries][1]
    csys = grid[CoordinateSystem]
    coord = grid[Coordinates]
    cellnodes = grid[CellNodes]
    bgeom = grid[BFaceGeometries][1]
    bfacenodes = grid[BFaceNodes]
    nbfaces = num_bfaces(grid)
    ncells = num_cells(grid)

    cellnodefactors = zeros(Tc, num_nodes(geom), ncells)
    celledgefactors = zeros(Tc, num_edges(geom), ncells)
    bfacenodefactors = zeros(Tc, num_nodes(bgeom), nbfaces)
    bfaceedgefactors = zeros(Tc, num_edges(bgeom), nbfaces)

    function cellwise_factors!(csys::Type{T}) where {T}
        nalloc = @allocations for icell in 1:ncells
            @views cellfactors!(
                geom, csys, coord, cellnodes, icell,
                cellnodefactors[:, icell], celledgefactors[:, icell]
            )
        end
        nalloc > 0 && @warn "$nalloc allocations in cell factor calculation"

        nalloc = @allocations for ibface in 1:nbfaces
            @views bfacefactors!(
                bgeom, csys, coord, bfacenodes, ibface,
                bfacenodefactors[:, ibface], bfaceedgefactors[:, ibface]
            )
        end
        return nalloc > 0 && @warn "$nalloc allocations in bface factor calculation"
    end

    cellwise_factors!(csys)
    system.assembly_data = CellwiseAssemblyData{Tc, Ti}(
        cellnodefactors,
        celledgefactors,
        grid[PColorPartitions],
        grid[PartitionCells]
    )
    return system.boundary_assembly_data = CellwiseAssemblyData{Tc, Ti}(
        bfacenodefactors, bfaceedgefactors, grid[PColorPartitions],
        grid[PartitionBFaces]
    )
end

"""
    update_grid_edgewise!(system, grid)

Recompute the edgewise bulk assembly data for `grid`.

Cell-local form factors are accumulated into region-by-node and region-by-edge
sparse matrices so each global edge can be assembled once per adjacent region.
Boundary form factors are stored as cellwise boundary assembly data.
"""
function update_grid_edgewise!(system::AbstractSystem{Tv, Tc, Ti, Tm}, grid) where {Tv, Tc, Ti, Tm}
    geom = grid[CellGeometries][1]
    csys = grid[CoordinateSystem]
    coord = grid[Coordinates]
    cellnodes = grid[CellNodes]
    cellregions = grid[CellRegions]
    bgeom = grid[BFaceGeometries][1]
    bfacenodes = grid[BFaceNodes]
    bfaceedges = grid[BFaceEdges]
    nbfaces = num_bfaces(grid)
    ncells = num_cells(grid)

    celledges = grid[CellEdges]
    bfacenodefactors = zeros(Tc, num_nodes(bgeom), nbfaces)
    bfaceedgefactors = zeros(Tc, num_edges(bgeom), nbfaces)
    cnf = ExtendableSparseMatrix{Tc, Ti}(num_cellregions(grid), num_nodes(grid))
    cef = ExtendableSparseMatrix{Tc, Ti}(num_cellregions(grid), num_edges(grid))

    nn::Int = num_nodes(geom)
    ne::Int = num_edges(geom)

    function edgewise_factors!(csys::Type{T}) where {T}
        cellnodefactors = zeros(Tv, nn)
        celledgefactors = zeros(Tv, ne)

        for icell in 1:ncells
            @views cellfactors!(geom, csys, coord, cellnodes, icell, cellnodefactors, celledgefactors)
            ireg = cellregions[icell]
            for inode in 1:nn
                cnf[ireg, cellnodes[inode, icell]] += cellnodefactors[inode]
            end

            for iedge in 1:ne
                cef[ireg, celledges[iedge, icell]] += celledgefactors[iedge]
            end
        end

        #        nalloc > 0 && @warn "$nalloc allocations in cell factor calculation"

        nalloc = @allocations for ibface in 1:nbfaces
            @views bfacefactors!(
                bgeom, csys, coord, bfacenodes, ibface,
                bfacenodefactors[:, ibface], bfaceedgefactors[:, ibface]
            )
        end
        return nalloc > 0 && @warn "$nalloc allocations in bface factor calculation"
    end

    edgewise_factors!(csys)

    partition_nodes = grid[PartitionNodes]
    partition_edges = grid[PartitionEdges]
    system.assembly_data = EdgewiseAssemblyData{Tc, Ti}(
        SparseMatrixCSC(cnf),
        SparseMatrixCSC(cef),
        grid[PColorPartitions],
        partition_nodes,
        partition_edges
    )

    return system.boundary_assembly_data = CellwiseAssemblyData{Tc, Ti}(
        bfacenodefactors, bfaceedgefactors, [1, 2],
        [1, num_bfaces(grid) + 1]
    )
end

################################################################################################
# Degree of freedom handling

"""
$(SIGNATURES)
    
Check if species is defined in node.
"""
isnodespecies(system::AbstractSystem, ispec, inode) = system.node_dof[ispec, inode] == ispec

# This would works only
# for those calculated earlier in the right way, so depends on context
# => speaks for dispatching the whole assembly methods on the system type
# => speaks for enabling homogeneous systems as well
# isdof(system::SparseSystem,ispec,inode) = true

"""
    $(SIGNATURES)

Check if species is defined in region.
"""
isregionspecies(system::AbstractSystem, ispec, ireg) = system.region_species[ispec, ireg] > 0

"""
    getnodedof(system, ispec, inode)

Return the global degree-of-freedom number for species `ispec` at node
`inode`, or `0` if the species is inactive there.
"""
function getnodedof end

"""
    firstnodedof(system, inode)

Return the first global degree-of-freedom number associated with node
`inode` in the system's DOF ordering.
"""
function firstnodedof end

"""
    lastnodedof(system, inode)

Return the last global degree-of-freedom number associated with node
`inode` in the system's DOF ordering.
"""
function lastnodedof end

"""
    getspecies(system, idof)

Return the species number associated with global degree of freedom `idof`.
"""
function getspecies end

firstnodedof(sys::DenseSystem{Tv}, K::Integer) where {Tv} = (K - 1) * num_species(sys) + 1
lastnodedof(sys::DenseSystem{Tv}, K::Integer) where {Tv} = K * num_species(sys)
getspecies(sys::DenseSystem{Tv}, idof) where {Tv} = mod1(idof, num_species(sys))
getnodedof(sys::DenseSystem{Tv}, ispec::Integer, inode::Integer) where {Tv} = (inode - 1) * num_species(sys) + ispec

firstnodedof(sys::SparseSystem, K::Integer) = sys.node_dof.colptr[K]
lastnodedof(sys::SparseSystem, K::Integer) = sys.node_dof.colptr[K + 1] - 1
getspecies(sys::SparseSystem, idof) = sys.node_dof.rowval[idof]
@inline function getnodedof(sys::SparseSystem{Tv, Tc, Ti}, ispec, inode) where {Tv, Tc, Ti}
    A = sys.node_dof
    coljfirstk = A.colptr[inode]
    coljlastk = A.colptr[inode + 1] - one(Ti)
    searchk = searchsortedfirst(A.rowval, ispec, coljfirstk, coljlastk, Base.Order.Forward)
    if searchk <= coljlastk && A.rowval[searchk] == ispec
        return searchk
    end
    return 0
end

##################################################################
"""
$(SIGNATURES)

Return the number of species slots in the system, i.e. the first dimension of
its solution arrays.
"""
num_species(system::AbstractSystem) = size(system.node_dof, 1)

##################################################################
"""
$(SIGNATURES)

Return the user data stored in `system.physics`.
"""
data(system::AbstractSystem) = system.physics.data

##################################################################
"""
$(SIGNATURES)

Set Dirichlet boundary condition for species ispec at boundary ibc:
    
``u_{ispec}=v`` on ``\\Gamma_{ibc}``

!!! info  
    Starting with version 0.14, it is preferable to define boundary conditions within the `bcondition` physics callback
"""
function boundary_dirichlet!(system::AbstractSystem{Tv}, ispec, ibc, v) where {Tv}
    increase_num_species!(system, ispec)
    system.boundary_factors[ispec, ibc] = Dirichlet(Tv)
    return system.boundary_values[ispec, ibc] = v
end

"""
      boundary_dirichlet!(system; species=1, region=1, value=0)

Keyword-argument version of the system-level Dirichlet setter.

!!! info
    Starting with version 0.14, it is preferable to define boundary conditions
    within the `bcondition` physics callback.
"""
function boundary_dirichlet!(system::AbstractSystem; species = 1, region = 1, value = 0)
    return boundary_dirichlet!(system, species, region, value)
end


##################################################################
"""
$(SIGNATURES)

Set Neumann boundary condition for species ispec at boundary ibc:

``\\mathrm{flux}_{ispec}\\cdot \\vec n=v`` on ``\\Gamma_{ibc}``
!!! info  
    Starting with version 0.14, it is preferable to define boundary conditions within the `bcondition` physics callback
"""
function boundary_neumann!(system::AbstractSystem, ispec, ibc, v)
    increase_num_species!(system, ispec)
    system.boundary_factors[ispec, ibc] = 0.0
    return system.boundary_values[ispec, ibc] = v
end

"""
      boundary_neumann!(system; species=0, region=0, value=0)

Keyword-argument version of the system-level Neumann setter.

!!! info
    Starting with version 0.14, it is preferable to define boundary conditions
    within the `bcondition` physics callback.
"""
boundary_neumann!(system::AbstractSystem; species = 0, region = 0, value = 0) = boundary_neumann!(system, species, region, value)


##################################################################
"""
$(SIGNATURES)

Set Robin boundary condition for species ispec at boundary ibc:

``\\mathrm{flux}_{ispec}\\cdot \\vec n + \\alpha u_{ispec}=v`` on ``\\Gamma_{ibc}``

!!! info  
    Starting with version 0.14, it is preferable to define boundary conditions within the `bcondition` physics callback
"""
function boundary_robin!(system::AbstractSystem, ispec, ibc, α, v)
    increase_num_species!(system, ispec)
    system.boundary_factors[ispec, ibc] = α
    return system.boundary_values[ispec, ibc] = v
end

"""
      boundary_robin!(system; species=0, region=0, factor=0, value=0)

Keyword-argument version of the system-level Robin setter.

!!! info
    Starting with version 0.14, it is preferable to define boundary conditions
    within the `bcondition` physics callback.
"""
function boundary_robin!(system::AbstractSystem; species = 0, region = 0, factor = 0, value = 0)
    return boundary_robin!(system, species, region, factor, value)
end


##################################################################
"""
$(SIGNATURES)

Number of species (size of first dimension) of solution array.
"""
num_species(a::AbstractArray) = size(a, 1)

"""
    _initialize_dirichlet!(U, system, data; time=0, λ=0, params=Float64[])

Initialize Dirichlet degrees of freedom in `U` from the boundary physics.

For every boundary node, the boundary reaction callback is evaluated with a
fresh `dirichlet_value` cache. Any values it records through
`boundary_dirichlet!` are written into `U`; legacy boundary arrays are then
applied as a fallback. `time`, `λ`, and `params` are forwarded in the callback
work vector.
"""
function _initialize_dirichlet!(
        U::AbstractMatrix,
        system::AbstractSystem{Tv, Tc, Ti, Tm},
        data;
        time = 0.0, λ = 0.0,
        params::Vector{Tp} = Float64[]
    ) where {Tv, Tp, Tc, Ti, Tm}

    _complete!(system)
    nspecies = num_species(system)
    bnode::Union{Nothing, BNode{Tc, Tc, Ti}} = nothing

    lock(system.gridaccesslock)
    try
        # this may trigger building infrastructure in the grid, so this
        # cannot be run in multithreaded code
        bnode = BNode(system, time, λ)
    finally
        unlock(system.gridaccesslock)
    end

    # setup unknowns to be passed
    UK = zeros(Tv, num_species(system) + length(params))
    for iparm in 1:length(params)
        UK[nspecies + iparm] = params[iparm]
    end
    u = unknowns(bnode, UK)

    # right hand side to be passed
    y = rhs(bnode, zeros(Tv, num_species(system)))

    # loop over all boundary faces
    for item in nodebatch(system.boundary_assembly_data)
        for ibnode in noderange(system.boundary_assembly_data, item)
            _fill!(bnode, system.boundary_assembly_data, ibnode, item)

            bnode.dirichlet_value .= Inf
            # set up solution vector, call boundary reaction
            @views UK[1:nspecies] .= U[:, bnode.index]
            system.physics.breaction(y, u, bnode, data)

            # Check for Dirichlet bc
            for ispec in 1:nspecies
                # Dirichlet bc given in breaction
                if !isinf(bnode.dirichlet_value[ispec])
                    U[ispec, bnode.index] = bnode.dirichlet_value[ispec]
                end

                # Dirichlet bc given after system creation (old API)
                if system.boundary_factors[ispec, bnode.region] ≈ Dirichlet(Tv)
                    U[ispec, bnode.index] = system.boundary_values[ispec, bnode.region]
                end
            end
        end
    end
    return
end

function _initialize!(U::AbstractMatrix, system::AbstractSystem, data; time = 0.0, λ = 0.0, params = Number[])
    _initialize_dirichlet!(U, system, data; time, λ, params)
    return _initialize_inactive_dof!(U, system)
end

function _eval_and_assemble_inactive_species(system::AbstractSystem, matrix, U, Uold, F) end

function _eval_and_assemble_inactive_species(system::DenseSystem, matrix, U, Uold, F)
    if system.species_homogeneous
        return
    end
    # Dense solution arrays contain entries for species which are not active
    # at every node. Give those entries the dummy equation U = Uold and a
    # unit diagonal so they neither affect active equations nor make the
    # Jacobian singular.
    for inode in 1:size(system.node_dof, 2)
        for ispec in 1:size(system.node_dof, 1)
            if !isnodespecies(system, ispec, inode)
                F[ispec, inode] += U[ispec, inode] - Uold[ispec, inode]
                idof = dof(F, ispec, inode)
                rawupdateindex!(matrix, +, 1.0, idof, idof)
            end
        end
    end
    return
end

function _initialize_inactive_dof!(U::AbstractMatrix, system::AbstractSystem) end

function _initialize_inactive_dof!(U::DenseSolutionArray, system::DenseSystem)
    if system.species_homogeneous
        return
    end
    # Sparse storage has no entries for inactive species. Dense storage does,
    # so keep those dummy entries at a deterministic zero value.
    for inode in 1:size(system.node_dof, 2)
        for ispec in 1:size(system.node_dof, 1)
            if !isnodespecies(system, ispec, inode)
                U[ispec, inode] = 0
            end
        end
    end
    return
end

function Base.show(io::IO, sys::AbstractSystem)
    str = "$(typeof(sys))(\n grid = $(sys.grid),\n  physics = $(sys.physics),\n  num_species = $(num_species(sys)))"
    sz = displaysize(io)
    return print_wrapped(io, str; replace_whitespace = false, subsequent_indent = "  ", width = sz[2])
end

#####################################################
has_generic_operator(sys::AbstractSystem) = sys.physics.generic_operator != nofunc
has_generic_operator_sparsity(sys::AbstractSystem) = sys.physics.generic_operator_sparsity != nofunc

##################################################################
"""
$(SIGNATURES)

Return the number of degrees of freedom in the system.

For dense systems this includes all `nspec × nnodes` entries; for sparse
systems it counts only active degrees of freedom. Methods also exist for
solution arrays.
"""
function num_dof(system::AbstractSystem) end

num_dof(system::SparseSystem) = nnz(system.node_dof)

num_dof(system::DenseSystem) = length(system.node_dof)

num_dof(a::DenseSolutionArray) = length(a)

num_dof(a::SparseSolutionArray) = nnz(a.u)

"""
$(SIGNATURES)

Return whether `u` is a solution array with the storage type and shape
required by `sys`.
"""
isunknownsof(u::Any, sys::AbstractSystem) = false
isunknownsof(u::DenseSolutionArray, sys::DenseSystem) = size(u) == size(sys.node_dof)
isunknownsof(u::SparseSolutionArray, sys::SparseSystem) = size(u) == size(sys.node_dof)

"""
    unknowns(system; inival=0, inifunc=nothing)

Create a solution array for `system`, using the system's value type.

`inival` may be a scalar fill value or `undef` to leave entries
uninitialized. Dense systems additionally accept an `nspec × nnodes` matrix.
If `inifunc` is given, it must have the source-callback signature and is
applied node by node to initialize the values.
"""
unknowns(system::AbstractSystem{Tv}; inival = zero(Tv), inifunc = nothing) where {Tv} = unknowns(Tv, system; inival, inifunc)

"""
    unknowns(Tu, system; inival=0, inifunc=nothing)

Create a solution array with element type `Tu`.

The storage type is determined by `system`: dense systems produce a
`DenseSolutionArray` and sparse systems a `SparseSolutionArray`.
"""
function unknowns(Tu::Type, system::AbstractSystem; inival = zero(Tu), inifunc = nothing) end

function unknowns(Tu::Type, system::SparseSystem; inival = zero(Tu), inifunc = nothing)
    a0 = Array{Tu}(undef, num_dof(system))
    if inival != undef
        fill!(a0, inival)
    end
    Ti = eltype(system.node_dof.colptr)

    u = SparseSolutionArray(
        SparseMatrixCSC(
            system.node_dof.m,
            system.node_dof.n,
            system.node_dof.colptr,
            system.node_dof.rowval,
            a0
        )
    )
    isa(inifunc, Function) && map!(inifunc, u, system)
    return u
end


"""
    $(TYPEDEF)

Partitioning mode which groups degrees of freedom by species/equation.
"""
struct Equationwise end

"""
    partitioning(system, mode)

Calculate a partition of the system's degree-of-freedom indices for use in
block preconditioners.

With [`Equationwise`](@ref), one index vector is returned per species.
"""
function partitioning(system::DenseSystem, ::Equationwise)
    len = length(system.node_dof)
    nspec = size(system.node_dof, 1)
    return [i:nspec:len for i in 1:nspec]
end

function partitioning(system::SparseSystem, ::Equationwise)
    node_dof = system.node_dof
    nspec = size(node_dof, 1)
    nnodes = size(node_dof, 2)
    count = zeros(Int, nspec)
    colptr = node_dof.colptr
    rowval = node_dof.rowval
    nzval = node_dof.nzval

    # how many unknowns are there for each species ?
    # to make things fast we want to avoid push!
    for i in 1:nnodes
        for j in colptr[i]:(colptr[i + 1] - 1)
            ispec = rowval[j]
            @assert ispec == nzval[j]
            if ispec == nzval[j]
                count[ispec] += 1
            end
        end
    end

    #
    # We no know how many parts are there
    # and can allocate
    #
    parts = [zeros(Int, c) for c in count]
    partcount = ones(Int, nspec)

    #
    # Sort unknown numbers into partitions
    #
    for i in 1:nnodes
        for j in colptr[i]:(colptr[i + 1] - 1)
            ispec = rowval[j]
            @assert ispec == nzval[j]
            if ispec == nzval[j]
                parts[ispec][partcount[ispec]] = j
                partcount[ispec] += 1
            end
        end
    end
    return parts
end

function unknowns(Tu::Type, system::DenseSystem; inival = zero(Tu), inifunc = nothing)
    a = DenseSolutionArray(Array{Tu, 2}(undef, size(system.node_dof)...))
    if isa(inival, Number)
        fill!(a, inival)
    elseif isa(inival, Matrix)
        a .= inival
    end
    isa(inifunc, Function) && map!(inifunc, a, system)
    return a
end

"""
    map(inifunc, system)

Create a solution array initialized by the node callback `inifunc`.

`inifunc` has the source-callback signature and must write into the node
unknown view it receives.
"""
function Base.map(inifunc::TF, sys::System) where {TF <: Function}
    return unknowns(sys; inifunc)
end

"""
    map(inival, system)

Create a solution array filled with the constant value `inival`.
"""
function Base.map(inival::TI, sys::System) where {TI <: Number}
    return unknowns(sys; inival)
end

"""
$(SIGNATURES)

Apply the node callback `inifunc` to the existing solution array `U` and
return `U`.

The callback receives a writable view of the node's unknown values and must
modify that view in place.
"""
function Base.map!(
        inifunc::TF,
        U::AbstractMatrix{Tu},
        system::System{Tv, Tc, Ti, Tm, TSpecMat}
    ) where {Tu, Tv, Tc, Ti, Tm, TSpecMat, TF}
    isunknownsof(U, system) || error("U is not unknowns of system")
    _complete!(system)
    grid = system.grid
    node = Node(system, 0, 0)
    nspecies::Int = num_species(system)
    UK = Array{Tu, 1}(undef, nspecies)

    for item in nodebatch(system.assembly_data)
        for inode in noderange(system.assembly_data, item)
            _fill!(node, system.assembly_data, inode, item)
            @views UK .= U[:, node.index]
            inifunc(unknowns(node, UK), node)
            K = node.index
            ireg = node.region
            for idof in firstnodedof(system, K):lastnodedof(system, K)
                ispec = getspecies(system, idof)
                if isregionspecies(system, ispec, ireg)
                    _set(U, idof, UK[ispec])
                end
            end
        end
    end
    return U
end

"""
$(SIGNATURES)

Reshape a degree-of-freedom vector into the solution-array storage type of
`system`.

The vector uses the system's DOF ordering. For dense systems, species vary
fastest within each node. Existing `DenseSolutionArray` and
`SparseSolutionArray` inputs are returned unchanged for their matching system
type.
"""
function Base.reshape(v::AbstractVector, system::AbstractSystem) end

Base.reshape(v::DenseSolutionArray, system::DenseSystem) = v

Base.reshape(v::SparseSolutionArray, sys::SparseSystem) = v

function Base.reshape(v::Vector, sys::DenseSystem)
    @assert length(v) == num_dof(sys)
    nspec = num_species(sys)
    return DenseSolutionArray(reshape(v, Int64(nspec), Int64(length(v) / nspec)))
end

function Base.reshape(v::Vector, system::SparseSystem)
    @assert length(v) == num_dof(system)
    return SparseSolutionArray(
        SparseMatrixCSC(
            system.node_dof.m,
            system.node_dof.n,
            system.node_dof.colptr,
            system.node_dof.rowval,
            v
        )
    )
end


####################################################################
# LEGACY

"""
````
System(grid,physics; kwargs...)
````
Create system with physics record.
!!! info  
    Starting with version 0.14, all physics data can be passed directly to the system constructor
"""
function System(
        grid::ExtendableGrid, physics::Physics;
        valuetype = coord_type(grid),
        indextype = index_type(grid),
        unknown_storage = :dense,
        matrixindextype = Int64,
        kwargs...
    )
    system = System(grid; valuetype, indextype, unknown_storage, matrixindextype, kwargs...)
    return physics!(system, physics)
end

"""
$(SIGNATURES)

Constructor for DenseSystem.
!!! compat  
    Will be removed in future versions
"""
function DenseSystem(grid, physics::Physics; matrixindextype = Int64)
    return System(grid, physics; matrixindextype = matrixindextype, unknown_storage = :dense)
end

"""
$(SIGNATURES)

Constructor for SparseSystem.
!!! compat  
    Will be removed in future versions
"""
function SparseSystem(grid, physics::Physics; matrixindextype = Int64)
    return System(grid, physics; matrixindextype = matrixindextype, unknown_storage = :sparse)
end
