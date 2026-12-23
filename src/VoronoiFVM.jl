"""
    VoronoiFVM

$(read(joinpath(@__DIR__, "..", "README.md"), String))
"""
module VoronoiFVM

using BandedMatrices: BandedMatrices, BandedMatrix, Zeros
using ADTypes: ADTypes, KnownJacobianSparsityDetector
import Colors
using CommonSolve: CommonSolve, solve, solve!
using DiffResults: DiffResults
using DocStringExtensions: DocStringExtensions, SIGNATURES, TYPEDEF,
    TYPEDFIELDS, TYPEDSIGNATURES
using ExtendableGrids: ExtendableGrids, BEdgeNodes, BFaceCells, BFaceEdges,
    BFaceGeometries, BFaceNodes, BFaceNormals, BFaceRegions,
    Cartesian1D, Cartesian2D, Cartesian3D, CellEdges,
    CellGeometries, CellNodes, CellRegions,
    CoordinateSystem, Coordinates, Cylindrical2D, Edge1D,
    EdgeCells, EdgeNodes, ExtendableGrid,
    Polar1D, Spherical1D, Tetrahedron3D,
    Triangle2D, Vertex0D, VoronoiFaceCenters, coord_type,
    dim_space, index_type, local_celledgenodes, num_bfaces,
    num_cells, num_edges, num_nodes, num_cellregions, num_bfaceregions, num_targets,
    simplexgrid, subgrid, tricircumcenter!,
    num_partitions, pcolor_partitions, pcolors, num_pcolors,
    PColorPartitions, PartitionCells, PartitionBFaces, PartitionNodes, PartitionEdges

using DifferentiationInterface: DifferentiationInterface,
    AutoSparse,
    AutoForwardDiff,
    prepare_jacobian

using ExtendableSparse: ExtendableSparse,
    ExtendableSparseMatrix,
    ExtendableSparseMatrixCSC,
    MTExtendableSparseMatrixCSC,
    AbstractExtendableSparseMatrixCSC,
    flush!, rawupdateindex!, updateindex!, nnznew

using ForwardDiff: ForwardDiff, value
using GridVisualize: GridVisualize, GridVisualizer
using InteractiveUtils: InteractiveUtils
using JLD2: JLD2, jldopen
using LinearAlgebra: LinearAlgebra, Diagonal, Tridiagonal, isdiag, ldiv!, norm
using LinearSolve: LinearSolve, LinearProblem,
    SparspakFactorization, UMFPACKFactorization, init, reinit!
using PrecompileTools: @compile_workload
using Printf: Printf, @sprintf
using Random: Random
using RecursiveArrayTools: RecursiveArrayTools, AbstractDiffEqArray, DiffEqArray
import RecursiveFactorization
using SciMLBase: SciMLBase
using SciMLPublic: @public
using SparseArrays: SparseArrays, SparseMatrixCSC, AbstractSparseMatrixCSC, dropzeros!, nonzeros,
    nzrange, spzeros, issparse, nnz
using SparseConnectivityTracer: SparseConnectivityTracer, TracerSparsityDetector
using SparseMatrixColorings: GreedyColoringAlgorithm, sparsity_pattern
using StaticArrays: StaticArrays, @SArray, @SMatrix
using Statistics: Statistics, mean
using TextWrap: print_wrapped

global _check_allocs = true

"""
    check_allocs()

Return the process-global flag controlling assembly-allocation warnings.

The solver measures allocations regardless of this setting; the flag only
controls whether a warning is emitted when the measured count exceeds the
diagnostic threshold. It is used by the test suite to detect unexpected
allocations in performance-critical in-place kernels.
"""
function check_allocs()
    global _check_allocs
    return _check_allocs
end

"""
    check_allocs!(enabled)

Enable (`true`) or disable (`false`) assembly-allocation warnings and return
the new setting.

This does not enable or disable the solver's allocation measurements
themselves. The test suite disables the warnings on Julia versions affected
by <https://github.com/JuliaLang/julia/issues/58634>, where allocation counts
are not reliable.
"""
function check_allocs!(v::Bool)
    global _check_allocs
    _check_allocs = v
    return _check_allocs
end

@public check_allocs, check_allocs!

"""
    $(TYPEDEF)

Abstract supertype for finite-volume geometry items.

Concrete subtypes represent nodes, boundary nodes, edges, and boundary edges.
`Tc` is the numeric type used for geometric data and `Ti` the integer type
used for indices. Geometry items give physics callbacks access to indices,
regions, and form factors without exposing the assembly data structures.
"""
abstract type AbstractGeometryItem{Tc <: Number, Ti <: Integer} end
export AbstractGeometryItem

"""
    $(TYPEDEF)

Abstract array-like supertype for stationary solution containers.

Concrete implementations are [`DenseSolutionArray`](@ref) and
[`SparseSolutionArray`](@ref). Entries are indexed as `a[ispec,inode]`, where
`ispec` is the species number and `inode` the grid-node number.
`solutionarray(a)` returns an existing solution array unchanged.
"""
abstract type AbstractSolutionArray{T, N} <: AbstractArray{T, N} end
Base.getindex(a::AbstractSolutionArray, i::Int, j::Int) = getindex(a.u, i, j)
Base.setindex!(a::AbstractSolutionArray, v, i::Int, j::Int) = setindex!(a.u, v, i, j)
Base.size(a::AbstractSolutionArray) = size(a.u)
solutionarray(a::AbstractSolutionArray) = a

export AbstractSolutionArray

include("vfvm_physics.jl")
@public Physics, AbstractPhysics, AbstractData, data

include("vfvm_functions.jl")
export fbernoulli
export fbernoulli_pm
export inplace_linsolve!


include("vfvm_history.jl")
export NewtonSolverHistory, TransientSolverHistory, details

include("vfvm_densesolution.jl")
include("vfvm_sparsesolution.jl")
@public dof, dofs, getdof, setdof!
export num_dof
export unknown_indices, SparseSolutionIndices

include("vfvm_transientsolution.jl")
export TransientSolution

include("vfvm_xgrid.jl")
export cartesian!, circular_symmetric!, spherical_symmetric!


"""
$(TYPEDEF)

Abstract supertype for finite-volume discretization data.

The type parameters describe the numeric type of unknown values (`Tv`),
coordinates (`Tc`), indices (`Ti`), and matrix entries (`Tm`). A concrete
system combines a grid, physics callbacks, species information, assembly
structures, and solver parameters.
"""
abstract type AbstractSystem{Tv <: Number, Tc <: Number, Ti <: Integer, Tm <: Integer} end
include("vfvm_geometryitems.jl")
include("vfvm_assemblydata.jl")
include("vfvm_system.jl")
include("vfvm_state.jl")
include("vfvm_assemblyworkspaces.jl")
export invalidate_state!
export unknowns
export num_species
export enable_species!
export enable_boundary_species!
export update_grid!
export boundary_dirichlet!
export boundary_neumann!
export boundary_robin!
export ramp
export physics!
export history, history_summary, history_details
export evaluate_residual_and_jacobian
export edgelength
export hasoutflownode, isoutflownode, outflownode
export parameters

@public System, AbstractSystem, SystemState

# export to be deprecated
export partitioning, Equationwise

include("vfvm_logging_exceptions.jl")
@public print_output!, log_output!

include("vfvm_formfactors.jl")
export meas, project
export unknown_indices
export edgevelocities, bfacevelocities, bfacenodefactors
export time, region, embedparam
export calc_divergences

include("vfvm_solvercontrol.jl")
export fixed_timesteps!, NewtonControl, SolverControl

include("vfvm_linsolve.jl")

include("vfvm_assembly.jl")
include("vfvm_solver.jl")
export solve!, solve

include("vfvm_postprocess.jl")
export nodeflux
export integrate
export l2norm, lpnorm
export w1pseminorm, h1seminorm
export w1pnorm, h1norm
export lpw1pnorm, l2h1norm
export lpw1pseminorm, l2h1seminorm
export nodevolumes
export nondelaunay

include("vfvm_testfunctions.jl")
export testfunction
export TestFunctionFactory
export integrate_TxFunc, integrate_TxSrc, integrate_∇TxFlux, integrate_TxEdgefunc
@public integrate_stdy, integrate_tran

include("vfvm_quantities.jl")
export ContinuousQuantity
export DiscontinuousQuantity
export InterfaceQuantity
export subgrids, views

include("vfvm_impedance.jl")
export impedance, freqdomain_impedance
export measurement_derivative

include("vfvm_diffeq_interface.jl")
export eval_rhs!, eval_jacobian!, mass_matrix, prepare_diffeq!

include("gridvisualize.jl")
export plothistory
include("precompile.jl")

end
