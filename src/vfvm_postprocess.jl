"""
$(TYPEDEF)

Matrix-valued result of region-wise solution integration.

`I[ispec,ireg]` is the integral of species `ispec` over cell region `ireg`,
or over boundary-face region `ireg` for boundary integration. The object
behaves as an `AbstractMatrix`; the underlying matrix is available as
`I.value`.
"""
struct SolutionIntegral{T} <: AbstractMatrix{T}
    value::Matrix{T}
end

Base.size(I::SolutionIntegral) = size(I.value)
Base.getindex(I::SolutionIntegral, ispec::Integer, ireg::Integer) = I.value[ispec, ireg]
Base.setindex!(I::SolutionIntegral, v, ispec::Integer, ireg::Integer) = I.value[ispec, ireg] = v

################################################################
"""
    integrate(system, F, U; boundary=false, data=system.physics.data)

Integrate a node callback `F(y,u,node,data)` region by region and return a
[`SolutionIntegral`](@ref).

`F` has the same callback signature as a reaction or storage term and `U` is
an `nspec × nnodes` solution array. With `boundary=false`, the entries are
cell-region integrals; with `boundary=true`, they are boundary-face-region
integrals:

``\\int_{\\Omega_j} F_i(U)\\, dx`` or ``\\int_{\\Gamma_j} F_i(U)\\, ds``.
"""
function integrate(
        system::AbstractSystem,
        F,
        U::AbstractMatrix{Tu};
        boundary = false,
        data = system.physics.data
    ) where {Tu}
    _complete!(system)
    grid = system.grid
    nspecies = num_species(system)
    res = zeros(Tu, nspecies)

    if boundary
        bnode = BNode(system)
        #!!!        bnode.time=time
        #!!!        bnode.embedparam=embedparam

        bfaceregions = grid[BFaceRegions]
        nbfaceregions = maximum(bfaceregions)
        integral = zeros(Tu, nspecies, nbfaceregions)

        for item in nodebatch(system.boundary_assembly_data)
            for ibnode in noderange(system.boundary_assembly_data, item)
                _fill!(bnode, system.boundary_assembly_data, ibnode, item)
                res .= zero(Tu)
                @views F(rhs(bnode, res), unknowns(bnode, U[:, bnode.index]), bnode, data)
                # Give the assembly closure its own local binding of the
                # accumulator. This avoids capturing (and boxing) the
                # outer variable; both bindings share the same array.
                let integral = integral
                    asm_res(idof, ispec) = integral[ispec, bnode.region] += bnode.fac * res[ispec]
                    assemble_res(bnode, system, asm_res)
                end
            end
        end
    else
        node = Node(system)
        #!!!        node.time=time
        #!!!        node.embedparam=embedparam
        cellregions = grid[CellRegions]
        ncellregions = maximum(cellregions)
        integral = zeros(Tu, nspecies, ncellregions)
        for item in nodebatch(system.assembly_data)
            for inode in noderange(system.assembly_data, item)
                _fill!(node, system.assembly_data, inode, item)
                res .= zero(Tu)
                @views F(rhs(node, res), unknowns(node, U[:, node.index]), node, data)
                let integral = integral
                    asm_res(idof, ispec) = integral[ispec, node.region] += node.fac * res[ispec]
                    assemble_res(node, system, asm_res)
                end
            end
        end
    end

    return SolutionIntegral(integral)
end

"""
    integrate(system, F, Ut; boundary=false, data=system.physics.data)

Integrate a node callback `F` independently for every state of the transient
solution `Ut`.

Return a `DiffEqArray` whose entries are the [`SolutionIntegral`](@ref) results
for the stored times. Use `boundary=true` to integrate over boundary-face
regions instead of cell regions; `data` is forwarded to `F`. The individual
entries have the form
``\\int_{\\Omega_j} F_i(U_k)\\, dx`` or ``\\int_{\\Gamma_j} F_i(U_k)\\, ds``.
"""
function integrate(
        system::AbstractSystem,
        F,
        U::AbstractTransientSolution;
        boundary = false,
        data = system.physics.data
    )
    integrals = [integrate(system, F, U.u[i]; boundary, data) for i in 1:length(U.t)]
    return DiffEqArray(integrals, U.t)
end

"""
    integrate(system, U; boundary=false, data=system.physics.data)

Integrate the solution itself region by region.

This is the convenience case of `integrate(system, F, U)` with
`F(y,u,node,data) = (y .= u)`, returning a [`SolutionIntegral`](@ref). With
`boundary=false` the entries are cell-region integrals; with `boundary=true`
they are boundary-face-region integrals:

``\\int_{\\Omega_j} U_i\\, dx`` or ``\\int_{\\Gamma_j} U_i\\, ds``.
"""
function integrate(system::AbstractSystem, U::AbstractMatrix; kwargs...)
    function f(f, u, node, data = nothing)
        return f .= u
    end
    return integrate(system, f, U; kwargs...)
end


"""
    edgeintegrate(system, F, U; boundary=false, data=system.physics.data)

Integrate an edge callback `F(y,u,edge,data)` region by region and return a
[`SolutionIntegral`](@ref).

Entry `(ispec,ireg)` accumulates the callback contribution over all edges in
cell region `ireg`. As for a flux callback, `u[ispec,1]` and `u[ispec,2]`
contain the values at the two edge endpoints. `data` defaults to
`system.physics.data`.

`boundary=true` is currently not implemented and throws an error.
"""
function edgeintegrate(
        system::AbstractSystem{Tv, Tc, Ti, Tm}, F::Tf, U::AbstractMatrix{Tu};
        boundary = false, data = system.physics.data
    ) where {Tu, Tv, Tc, Ti, Tm, Tf}
    _complete!(system)
    grid = system.grid
    dim = dim_space(grid)
    nspecies = num_species(system)
    res = zeros(Tu, nspecies)
    nparams = system.num_parameters

    UKL = Array{Tv, 1}(undef, 2 * nspecies + nparams)

    if boundary
        error("missing implementation of boundary edge integrals")
    else
        edge = Edge(system)
        cellregions = grid[CellRegions]
        ncellregions = maximum(cellregions)
        integral = zeros(Tu, nspecies, ncellregions)
        for item in edgebatch(system.assembly_data)
            for iedge in edgerange(system.assembly_data, item)
                _fill!(edge, system.assembly_data, iedge, item)
                @views UKL[1:nspecies] .= U[:, edge.node[1]]
                @views UKL[(nspecies + 1):(2 * nspecies)] .= U[:, edge.node[2]]
                res .= zero(Tv)
                @views F(rhs(edge, res), unknowns(edge, UKL), edge, data)
                let integral = integral
                    function asm_res(idofK, idofL, ispec)
                        h = meas(edge)
                        # In a simplex mesh, the edge's control-volume ("diamond") weight
                        # is h^2 * edge.fac / dim. The factor edge.fac already
                        # contains the dual-face/edge-length ratio.
                        return integral[ispec, edge.region] += h^2 * edge.fac * res[ispec] / dim
                    end
                    assemble_res(edge, system, asm_res)
                end
            end
        end
    end
    return SolutionIntegral(integral)
end

############################################################################
"""
    nodeflux(system, F, U; data=system.physics.data)

Reconstruct an edge callback `F` (usually a flux) as a vector-valued function
at the grid nodes.

The result is a `dim × nspec × nnodes` array `nf`, where
`nf[:,ispec,inode]` is the reconstructed flux density of species `ispec` at
node `inode`. It can be interpreted as a piecewise-linear vector field in the
finite-element space spanned by the discretization nodes.

The reconstruction uses the "magic formula" of R. Eymard, T. Gallouët, and
R. Herbin, IMA Journal of Numerical Analysis (2006) 26, 326–353, Lemma 2.4
(also: [hal.science/hal-00004840](https://hal.science/hal-00004840)).
`data` is passed to `F` and defaults to `system.physics.data`.

There may be unresolved artifacts at domain corners; boundary values should
therefore be interpreted with care.
"""
function nodeflux(
        system::AbstractSystem{Tv, Tc, Ti, Tm}, F::Tf, U::AbstractArray{Tu, 2};
        data = system.physics.data
    ) where {Tu, Tv, Tc, Ti, Tm, Tf}
    _complete!(system)
    grid = system.grid
    dim = dim_space(grid)
    nnodes = num_nodes(grid)
    nspecies = num_species(system)
    nodeflux = zeros(Tu, dim, nspecies, nnodes)
    edgeflux = zeros(Tu, nspecies)
    xsigma = grid[VoronoiFaceCenters]
    coord = grid[Coordinates]
    nodevol = zeros(Tv, nnodes)
    cellnodes = grid[CellNodes]
    physics = system.physics
    edge = Edge(system)
    node = Node(system)
    res = zeros(Tu, nspecies)

    # !!! TODO Parameter handling here
    UKL = Array{Tu, 1}(undef, 2 * nspecies)

    # Accumulate the edge flux at its two endpoints. xsigma is the center
    # of the Voronoi face associated with the edge, so the vectors below point
    # from the respective endpoint to that face center. Division by the
    # accumulated control-volume measure after the loop converts these sums
    # into nodal flux densities.
    for item in edgebatch(system.assembly_data)
        for iedge in edgerange(system.assembly_data, item)
            _fill!(edge, system.assembly_data, iedge, item)
            K = edge.node[1]
            L = edge.node[2]
            @views UKL[1:nspecies] .= U[:, edge.node[1]]
            @views UKL[(nspecies + 1):(2 * nspecies)] .= U[:, edge.node[2]]
            res .= zero(Tv)
            @views F(rhs(edge, res), unknowns(edge, UKL), edge, data)

            function asm_res(idofK, idfoL, ispec)
                @views nodeflux[:, ispec, K] .+= edge.fac * res[ispec] * (xsigma[:, edge.index] - coord[:, K])
                return @views nodeflux[:, ispec, L] .-= edge.fac * res[ispec] * (xsigma[:, edge.index] - coord[:, L])
            end
            assemble_res(edge, system, asm_res)
        end
    end

    for item in nodebatch(system.assembly_data)
        for inode in noderange(system.assembly_data, item)
            _fill!(node, system.assembly_data, inode, item)
            nodevol[node.index] += node.fac
        end
    end

    for inode in 1:nnodes
        @views nodeflux[:, :, inode] /= nodevol[inode]
    end
    return nodeflux
end

"""
    nodeflux(system, U; data=system.physics.data)

Reconstruct the system flux `system.physics.flux` at the grid nodes. See
[`nodeflux(system,F,U;data)`](@ref) for the result layout and reconstruction
method.

The flux of species `ispec` can be plotted with
`GridVisualize.vectorplot`, for example:

```julia
ispec = 3
vis = GridVisualizer(Plotter=Plotter)
scalarplot!(vis, grid, solution[ispec, :], clear=true, colormap=:summer)
vectorplot!(vis, grid, nf[:, ispec, :], clear=false)
reveal(vis)
```
"""
function nodeflux(
        system::AbstractSystem{Tv, Tc, Ti, Tm}, U::AbstractArray{Tu, 2};
        data = system.physics.data
    ) where {Tu, Tv, Tc, Ti, Tm}
    return nodeflux(system, system.physics.flux, U)
end

#####################################################################################
"""
    $(SIGNATURES)

Compute a norm of the stored solution data after initializing inactive dense
degrees of freedom.

For dense systems this delegates to `LinearAlgebra.norm(u, p)` on the
`nspec × nnodes` matrix. In particular, the default `p=2` is the matrix
spectral norm, not the Euclidean norm of the flattened degree-of-freedom
vector. The sparse method uses the vector norm of the stored nonzero values
instead.
"""
function LinearAlgebra.norm(system::DenseSystem, u::DenseSolutionArray, p::Number = 2)
    _initialize_inactive_dof!(u, system)
    _complete!(system)
    return norm(u, p)
end

function LinearAlgebra.norm(system::DenseSystem, u::Matrix, p::Number = 2)
    _initialize_inactive_dof!(u, system)
    _complete!(system)
    return norm(u, p)
end

"""
    $(SIGNATURES)

Compute the `p`-norm of the active stored degree-of-freedom values
`u.u.nzval`.

This differs from the dense method, which applies the matrix norm directly
to the `nspec × nnodes` solution array.
"""
LinearAlgebra.norm(system::SparseSystem, u::SparseSolutionArray, p::Number = 2) = LinearAlgebra.norm(u.u.nzval, p)

"""
    $(SIGNATURES)

Compute the weighted discrete ``L^p`` norm

```math
\\left(\\sum_i w_i \\int_\\Omega u_i^p\\,dx\\right)^{1/p},
```

where `species_weights[i] = w_i`. For `p=2` this is the usual weighted
``L^2`` norm. The implementation uses `u^p` (not `abs(u)^p`), so general `p`
should only be used when that expression is meaningful for the solution
values, in particular for positive solutions or even integer `p`.
"""
function lpnorm(sys, u, p, species_weights = ones(num_species(sys)))
    _complete!(sys)
    nspec = num_species(sys)
    II = integrate(sys, (y, u, node, data = nothing) -> y .= u .^ p, u)
    return (sum([sum(II[i, :]) for i in 1:nspec] .* species_weights))^(1 / p)
end

"""
    $(SIGNATURES)

Compute the weighted discrete ``L^2(\\Omega)`` norm

```math
\\left(\\sum_i w_i \\int_\\Omega u_i^2\\,dx\\right)^{1/2},
```

with `species_weights[i] = w_i`.
"""
function l2norm(sys, u, species_weights = ones(num_species(sys)))
    _complete!(sys)
    return lpnorm(sys, u, 2, species_weights)
end

"""
    $(SIGNATURES)

Compute the weighted discrete ``W^{1,p}(\\Omega)`` seminorm from edge
differences:

```math
\\left(\\sum_i w_i \\int_\\Omega
\\left(\\frac{u_{i,K}-u_{i,L}}{h_{KL}}\\right)^p dx\\right)^{1/p}.
```

`species_weights[i] = w_i`. At the discrete level, an edge of length `h`
and form factor `fac` contributes `fac * h^(2-p) * (u_K-u_L)^p` to the
accumulated `p`-th power. For `p=2` this reduces to the usual edge
contribution `fac * (u_K-u_L)^2` of the weighted ``H^1`` seminorm.

The implementation uses the signed difference to the power `p`, not its
absolute value.
"""
function w1pseminorm(sys, u, p, species_weights = ones(num_species(sys)))
    _complete!(sys)
    nspec = num_species(sys)
    dim = dim_space(sys.grid)
    function f(y, u, edge, data = nothing)
        h = meas(edge)
        for ispec in 1:nspec
            y[ispec] = dim * ((u[ispec, 1] - u[ispec, 2]) / h)^p
        end
        return
    end
    II = edgeintegrate(sys, f, u)
    return (sum([sum(II[i, :]) for i in 1:nspec] .* species_weights))^(1 / p)
end

"""
    $(SIGNATURES)

Compute the weighted discrete ``H^1(\\Omega)`` seminorm, using
`w1pseminorm(sys,u,2,species_weights)`.
"""
function h1seminorm(sys, u, species_weights = ones(num_species(sys)))
    _complete!(sys)
    return w1pseminorm(sys, u, 2, species_weights)
end

"""
    $(SIGNATURES)

Compute the package's weighted discrete ``W^{1,p}`` norm quantity.

This is defined as
`lpnorm(sys,u,p,species_weights) + w1pseminorm(sys,u,p,species_weights)`, i.e.
the sum of the separately normalized function and gradient contributions.
It is not `(lpnorm^p + seminorm^p)^(1/p)`.
"""
function w1pnorm(sys, u, p, species_weights = ones(num_species(sys)))
    _complete!(sys)
    return lpnorm(sys, u, p, species_weights) + w1pseminorm(sys, u, p, species_weights)
end

"""
    $(SIGNATURES)

Compute the weighted discrete ``H^1(\\Omega)`` norm quantity, using
`w1pnorm(sys,u,2,species_weights)`. As described for `w1pnorm`, this is the
sum of the ``L^2`` norm and ``H^1`` seminorm, not the square root of their
squared sum.
"""
function h1norm(sys, u, species_weights = ones(num_species(sys)))
    _complete!(sys)
    return w1pnorm(sys, u, 2, species_weights)
end

# Composite trapezoidal integration in time of spatialnorm^p. Interior
# samples use half the distance to their two neighbors; the first and last
# samples use half of the adjacent interval.
function _bochnernorm(sys, u::TransientSolution, p, species_weights, spatialnorm::F) where {F}
    _complete!(sys)
    n = length(u.t)
    nrm = spatialnorm(sys, u.u[1], p, species_weights)^p * (u.t[2] - u.t[1]) / 2
    for i in 2:(n - 1)
        nrm += spatialnorm(sys, u.u[i], p, species_weights)^p * (u.t[i + 1] - u.t[i - 1]) / 2
    end
    nrm += spatialnorm(sys, u.u[n], p, species_weights)^p * (u.t[end] - u.t[end - 1]) / 2
    return nrm^(1 / p)
end

"""
    $(SIGNATURES)

Compute the weighted discrete ``L^p([0,T];W^{1,p}(\\Omega))`` norm quantity of a transient solution.

The spatial quantity `w1pnorm` is evaluated at each stored time, raised to
the power `p`, integrated over time by the composite trapezoidal rule, and
finally raised to `1/p`.
"""
function lpw1pnorm(sys, u::TransientSolution, p, species_weights = ones(num_species(sys)))
    return _bochnernorm(sys, u, p, species_weights, w1pnorm)
end

"""
    $(SIGNATURES)

Compute the weighted discrete ``L^p([0,T];W^{1,p}(\\Omega))`` seminorm of a transient solution, using `w1pseminorm` as the spatial
quantity.

The spatial values are raised to the power `p`, integrated over time by the
composite trapezoidal rule, and finally raised to `1/p`.
"""
function lpw1pseminorm(sys, u::TransientSolution, p, species_weights = ones(num_species(sys)))
    return _bochnernorm(sys, u, p, species_weights, w1pseminorm)
end

"""
    $(SIGNATURES)

Compute the weighted discrete ``L^2([0,T];H^1(\\Omega))`` seminorm of a transient solution, i.e.
`lpw1pseminorm(sys,u,2,species_weights)`.
"""
function l2h1seminorm(sys, u::TransientSolution, species_weights = ones(num_species(sys)))
    return lpw1pseminorm(sys, u, 2, species_weights)
end

"""
    $(SIGNATURES)

Compute the weighted discrete ``L^2([0,T];H^1(\\Omega))`` norm quantity of a transient solution, i.e.
`lpw1pnorm(sys,u,2,species_weights)`.
"""
function l2h1norm(sys, u::TransientSolution, species_weights = ones(num_species(sys)))
    return lpw1pnorm(sys, u, 2, species_weights)
end

"""
    $(SIGNATURES)

Return a vector of control-volume measures, one per grid node.

Entry `inode` is the sum of the node's contributions from all adjacent cells,
and therefore equals the volume of its Voronoi cell (length/area in lower
dimensions, with coordinate-system weights where applicable).
"""
function nodevolumes(system)
    _complete!(system)
    if isnothing(system.assembly_data)
        update_grid!(system)
    end
    node = Node(system)
    nodevol = zeros(num_nodes(system.grid))
    for item in nodebatch(system.assembly_data)
        for inode in noderange(system.assembly_data, item)
            _fill!(node, system.assembly_data, inode, item)
            nodevol[node.index] += node.fac
        end
    end
    return nodevol
end

"""
    nondelaunay(grid; tol=1.0e-16, verbose=false)

Return the edges whose assembled edge form factor is negative.

Each tuple in the result has the form
`(node1, node2, cellregion, edgefactor)` and is reported only if
`edgefactor < -abs(tol)`. An empty result means that the grid is
boundary-conforming Delaunay with respect to every cell region, up to `tol`.

`verbose=true` emits a warning for each offending edge. The final summary is
always logged.
"""
function nondelaunay(grid; tol = 1.0e-16, verbose = false)
    atol = abs(tol)
    sys = System(grid; unknown_storage = :dense, species = [1], assembly = :edgewise)
    update_grid!(sys)
    # The edgewise system stores one sparse column per grid edge. Within
    # column i, rowval[k] is the adjacent cell region and nzval[k] its edge
    # form factor; a negative value indicates a non-Delaunay dual face.
    (; colptr, rowval, nzval) = sys.assembly_data.edgefactors
    ndelaunay = Tuple{Int, Int, Int, Float64}[]
    enodes = grid[EdgeNodes]
    coord = grid[Coordinates]
    for i in 1:(length(colptr) - 1)
        delaunay = true
        for k in colptr[i]:(colptr[i + 1] - 1)
            if nzval[k] < -atol
                if verbose
                    @warn "Non-Delaunay edge: $(coord[:, enodes[1, i]]), $(coord[:, enodes[2, i]]), region=$(rowval[k])"
                end
                push!(ndelaunay, (enodes[1, i], enodes[2, i], rowval[k], nzval[k]))
            end
        end
    end
    @info "nondelaunay:  $(length(ndelaunay)) non-Delaunay edges detected"
    return ndelaunay
end
