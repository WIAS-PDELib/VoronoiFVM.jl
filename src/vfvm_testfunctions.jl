################################################
"""
$(TYPEDEF)

Data structure used to calculate test functions for boundary-flux
calculations.

The factory owns a private scalar Laplace system whose solution is the test
function. Type parameters are:
- `Tu`: value type of the test function;
- `Tv`: value type of the original system.

Repeated calls to [`testfunction`](@ref) reuse and mutate `state` and its
boundary data, so a factory should not be used concurrently.

Fields:
$(TYPEDFIELDS)
"""
mutable struct TestFunctionFactory{Tu, Tv}
    """
    Original system whose grid and parameters define the test function.
    """
    system::AbstractSystem{Tv}

    """
    State of the private scalar Laplace system used to compute the test
    function.
    """
    state::SystemState{Tu}

    """
    Solver control supplying the linear solver for the test-function solve.
    """
    control::SolverControl
end

################################################
"""
    TestFunctionFactory(system; control=SolverControl())

Construct a test-function factory for `system`.

A private scalar Laplace system is created on the same grid and one species
is enabled in every cell region. `control` supplies the linear-solver
configuration used by [`testfunction`](@ref).
"""
function TestFunctionFactory(system::AbstractSystem{Tv}; control = SolverControl()) where {Tv}
    # Unit-conductivity Laplace operator: the scalar flux is u_K-u_L and the
    # storage term is u. Together with the boundary data set in
    # testfunction, these determine the desired harmonic test function.
    physics = Physics(;
        flux = function (f, u, edge, data)
            return f[1] = u[1] - u[2]
        end,
        storage = function (f, u, node, data)
            return f[1] = u[1]
        end
    )
    tfsystem = System(system.grid, physics; unknown_storage = :dense)
    enable_species!(tfsystem, 1, [i for i in 1:num_cellregions(system.grid)])
    state = SystemState(tfsystem)
    return TestFunctionFactory(system, state, control)
end

############################################################################
"""
    testfunction(factory::TestFunctionFactory, bc0, bc1)

Create a test function ``T`` on the domain of the factory's original system.

`bc0` and `bc1` are collections of boundary-region indices. The boundary
regions are partitioned into ``B_N`` (all remaining regions), ``B_0=bc0``,
and ``B_1=bc1``. Create ``T`` by solving
```math
   -Δ T =0 \\quad \\text{in}\\; Ω
```
such that
- ``∇  T ⋅  \\vec n|_{Γ_i}=  0`` for ``i∈ B_N``
- ``T|_{Γ_i} = 0`` for  ``i∈ B_0``,
- ``T|_{Γ_i} = 1`` for  ``i∈ B_1``.

Return the vector representing `T`.

The factory's private system and boundary arrays are mutated, so repeated
calls should be treated as sequential and must not be run concurrently.
"""
function testfunction(factory::TestFunctionFactory{Tv}, bc0, bc1) where {Tv}
    u = unknowns(factory.state.system)
    f = unknowns(factory.state.system)
    u .= 0
    f .= 0

    factory.state.system.boundary_factors .= 0
    factory.state.system.boundary_values .= 0

    # Boundary assembly forms D*(u-boundary_value). At the zero initial
    # state, boundary_value=-1 therefore produces the right-hand side of the
    # direct solve for a test function equal to 1 on this region.
    for i in 1:length(bc1)
        factory.state.system.boundary_factors[1, bc1[i]] = Dirichlet(Tv)
        factory.state.system.boundary_values[1, bc1[i]] = -1
    end

    for i in 1:length(bc0)
        factory.state.system.boundary_factors[1, bc0[i]] = Dirichlet(Tv)
        factory.state.system.boundary_values[1, bc0[i]] = 0
    end

    eval_and_assemble(
        factory.state.system, u, u, f,
        factory.state.matrix, factory.state.generic_matrix, factory.state.dudp,
        Inf, Inf, 0.0, nothing, zeros(0);
        workspaces = assembly_workspaces!(factory.state, nothing),
    )

    _initialize!(u, factory.state.system, nothing)

    method_linear = factory.control.method_linear
    if isnothing(method_linear)
        method_linear = UMFPACKFactorization()
    end

    p = LinearProblem(SparseMatrixCSC(factory.state.matrix), dofs(f))
    sol = solve(p, method_linear)
    return sol.u
end

############################################################################
"""
     integrate(system, T, U::AbstractMatrix)

Calculate test function integral for a steady state solution ``u``  
``∫_Γ T \\vec j(u) ⋅ \\vec n dω ≈ I_{flux}(j,T,u) + I_{func}(r,T,u) - I_{src}(f,T) ``,
see the definition of [test function integral contributions](@ref discrete_appr).

The result is an `nspec` vector giving one value for each species. If an edge
reaction is present, `integrate_TxEdgefunc` is added as well.

Keyword arguments `params` and `data` are forwarded to the contributing
integrals; `params` must have length `system.num_parameters`.
"""
function integrate(
        system::AbstractSystem,
        T::Vector{Tv},
        U::AbstractMatrix{Tu};
        kwargs...
    ) where {Tu, Tv}
    I_react = integrate_TxFunc(system, T, system.physics.reaction, U; kwargs...)
    I_src = integrate_TxSrc(system, T, system.physics.source; kwargs...)
    I_flux = integrate_∇TxFlux(system, T, system.physics.flux, U; kwargs...)

    I = I_flux + I_react - I_src

    if system.physics.edgereaction != nofunc
        I += integrate_TxEdgefunc(system, T, system.physics.edgereaction, U; kwargs...)
    end

    return I
end

############################################################################

"""
    integrate(system, T, U::AbstractTransientSolution; rate=true, params, data)

Calculate test function integrals for the transient solution  
``∫_Γ T \\vec j(u^n) ⋅ \\vec n dω ≈ I_{flux}(j,T,u^n) + I_{func}(r,T,u^n) +\\frac{I_{func}(s,T,u^n)-I_{func}(s,T,u^{n-1})}{t^n-t^{n-1}} - I_{src}(f,T)``
for each time interval ``(t^{n-1}, t^n)``, see the definition of [test function integral contributions](@ref discrete_appr).

Keyword arguments:
- `params`: parameter vector used for `U`; its length must equal
  `system.num_parameters`. Default: `[]`.
- `data`: user data used for `U`. Default: `data(system)`.
- `rate`: if `true` (default), divide each per-step result by `Δt`; otherwise
  return the per-step result unchanged.

Note that the five-argument method already divides the storage difference by
`Δt`. Consequently, `rate=true` applies another division of the complete
result by `Δt`; this is the implemented behavior.

The result is a `DiffEqArray` with one `nspec` vector per time interval.
"""
function integrate(
        sys::AbstractSystem,
        T::Vector,
        U::AbstractTransientSolution;
        rate = true,
        kwargs...
    )
    nsteps = length(U.t) - 1
    integral = [ integrate(sys, T, U.u[istep + 1], U.u[istep], U.t[istep + 1] - U.t[istep]; kwargs...) / (rate ? U.t[istep + 1] - U.t[istep] : 1) for istep in 1:nsteps ]
    return DiffEqArray(integral, U.t[2:end])
end


"""
     integrate(system, T, U::AbstractMatrix, Uold::AbstractMatrix, Δt; kwargs...)

Calculate test function integrals for the implicit Euler time step results ``u^n≡`` `U` and
``u^{n-1}≡`` `Uold` as 
``∫_Γ T \\vec j(u^n) ⋅ \\vec n dω ≈ I_{flux}(j,T,u^n) + I_{func}(r,T,u^n) +\\frac{I_{func}(s,T,u^n)-I_{func}(s,T,u^{n-1})}{Δt} - I_{src}(f,T)``,
see the definition of [test function integral contributions](@ref discrete_appr).

Keyword arguments:
- `params`: parameter vector used for `U` and `Uold`; its length must equal
  `system.num_parameters`. Default: `[]`.
- `data`: user data used for the callbacks. Default: `data(system)`.

The implemented combination is
`I_flux + I_react - I_src + (I_stor - I_oldstor)/Δt`, plus the edge-reaction
integral when present. The result is an `nspec` vector with one value per
species.
"""
function integrate(
        system::AbstractSystem,
        T,
        U::AbstractMatrix{Tv},
        Uold::AbstractMatrix{Tv},
        tstep;
        kwargs...
    ) where {Tv}

    I_react = integrate_TxFunc(system, T, system.physics.reaction, U; kwargs...)
    I_stor = integrate_TxFunc(system, T, system.physics.storage, U; kwargs...)
    I_oldstor = integrate_TxFunc(system, T, system.physics.storage, Uold; kwargs...)
    I_src = integrate_TxSrc(system, T, system.physics.source; kwargs...)
    I_flux = integrate_∇TxFlux(system, T, system.physics.flux, U; kwargs...)
    I = I_flux + I_react - I_src + (I_stor - I_oldstor) / tstep
    if system.physics.edgereaction != nofunc
        I += integrate_TxEdgefunc(system, T, system.physics.edgereaction, U; kwargs...)
    end
    return I
end

"""
    integrate_TxFunc(system, T, f!, U; kwargs...)

Calculate ``I_{func}(f!,T, U)=∫_Ω T⋅ f!(U) dω`` for a test function `T` and unknown vector `U`.

`f!` must have the same signature as a storage or reaction callback. Its
input work vector has the layout `[U[:,inode]; params]`, and `node.fac` is
the nodal quadrature weight. `params` must have length
`system.num_parameters`; `data` defaults to `system.physics.data`.

See the definition of [test function integral contributions](@ref discrete_appr).
"""
function integrate_TxFunc(
        system::AbstractSystem, T, func!::Tfunc,
        U::AbstractMatrix{Tv};
        params = Tv[], data = system.physics.data
    ) where {Tfunc, Tv}
    grid = system.grid
    nspecies = num_species(system)
    integral = zeros(Tv, nspecies)
    nparams = system.num_parameters
    @assert nparams == length(params)

    physics = system.physics
    node = Node(system, 0.0, 1.0)

    # Callback layout: [U_1,...,U_nspec, p_1,...,p_nparams]. Only the
    # unknown entries are refreshed per node; the parameter tail is set once.
    UK = Array{Tv, 1}(undef, nspecies + nparams)
    YK = Array{Tv, 1}(undef, nspecies)

    if nparams > 0
        UK[(nspecies + 1):end] .= params
    end
    VK = unknowns(node, UK)

    for item in nodebatch(system.assembly_data)
        for inode in noderange(system.assembly_data, item)
            _fill!(node, system.assembly_data, inode, item)
            for ispec in 1:nspecies
                UK[ispec] = U[ispec, node.index]
            end
            YK .= zero(Tv)
            func!(YK, VK, node, data)
            for ispec in 1:nspecies
                integral[ispec] += node.fac * YK[ispec] * T[node.index]
            end
        end
    end
    return integral
end

"""
    integrate_TxSrc(system, T, f!; kwargs...)

Calculate ``I_{src}(f!,T)=∫_Ω T⋅ f! dω`` for a test function `T`.

`f!` must have the source-callback signature `f!(y,node,data)`. `params`
must have length `system.num_parameters`, and `data` defaults to
`system.physics.data`.
"""
function integrate_TxSrc(
        system::AbstractSystem{Tv}, T, src!::Tsrc;
        params = Tv[], data = system.physics.data
    ) where {Tsrc, Tv}
    grid = system.grid
    nspecies = num_species(system)
    integral = zeros(Tv, nspecies)
    nparams = system.num_parameters
    @assert nparams == length(params)

    physics = system.physics
    node = Node(system, 0.0, 1.0)

    YK = Array{Tv, 1}(undef, nspecies)


    for item in nodebatch(system.assembly_data)
        for inode in noderange(system.assembly_data, item)
            _fill!(node, system.assembly_data, inode, item)
            YK .= zero(Tv)
            src!(YK, node, data)
            for ispec in 1:nspecies
                integral[ispec] += node.fac * YK[ispec] * T[node.index]
            end
        end
    end
    return integral
end

"""
      integrate_∇TxFlux(system, T, f!, U; kwargs...)

Calculate ``I_{flux}(f!,T,U)=∫_Ω ∇T⋅ f!(U) dω`` for a test function `T` and unknown vector `U`.

`f!` must have the flux-callback signature. Its input work vector is laid out
as `[U[:,K]; U[:,L]; params]`, where `K` and `L` are the edge endpoints.
`params` must have length `system.num_parameters`, and `data` defaults to
`system.physics.data`.
"""
function integrate_∇TxFlux(
        system::AbstractSystem,
        T,
        flux!::Tflux,
        U::AbstractMatrix{Tv};
        params = Tv[],
        data = system.physics.data
    ) where {Tflux, Tv}
    grid = system.grid
    nspecies = num_species(system)
    integral = zeros(Tv, nspecies)
    nparams = system.num_parameters
    @assert nparams == length(params)

    edge = Edge(system, 0.0, 1.0)
    # Callback layout: [U_K, U_L, params]. The two endpoint blocks are
    # refreshed per edge and the parameter tail is set once.
    UKL = Array{Tv, 1}(undef, 2 * nspecies + nparams)
    YK = Array{Tv, 1}(undef, nspecies)

    if nparams > 0
        UKL[(2 * nspecies + 1):end] .= params
    end

    VKL = unknowns(edge, UKL)

    for item in edgebatch(system.assembly_data)
        for iedge in edgerange(system.assembly_data, item)
            _fill!(edge, system.assembly_data, iedge, item)
            @views UKL[1:nspecies] .= U[:, edge.node[1]]
            @views UKL[(nspecies + 1):(2 * nspecies)] .= U[:, edge.node[2]]
            YK .= zero(Tv)
            flux!(YK, VKL, edge, data)
            for ispec in 1:nspecies
                # Multiplying the edge flux by T_K-T_L turns the
                # edge contribution into the test-function-gradient
                # integral.
                integral[ispec] += edge.fac * YK[ispec] * (T[edge.node[1]] - T[edge.node[2]])
            end
        end
    end
    return integral
end

"""
      integrate_∇TxFlux(system, T, U; kwargs...)

Calculate ``I_{flux}(f!,T, U)=∫_Ω ∇T⋅ f!(U) dω`` for a test function `T` and unknown vector `U`,
where `flux!` is the system flux.
"""
integrate_∇TxFlux(system, T, U; kwargs...) = integrate_∇TxFlux(system, T, system.physics.flux, U; kwargs...)

"""
      integrate_TxEdgefunc(system, T, f!, U; kwargs...)

Calculate ``∫_Ω T⋅ f!(U) dω`` for a test function `T` and unknown vector `U`.

`f!` has the same input layout as a flux callback but describes an
edge-reaction term. `params` must have length `system.num_parameters`, and
`data` defaults to `system.physics.data`.
"""
function integrate_TxEdgefunc(
        system::AbstractSystem, T, func!::Tfunc, U::AbstractMatrix{Tv};
        params = Tv[], data = system.physics.data
    ) where {Tfunc, Tv}
    grid = system.grid
    nspecies = num_species(system)
    integral = zeros(Tv, nspecies)
    nparams = system.num_parameters
    @assert nparams == length(params)

    edge = Edge(system, 0.0, 1.0)
    UKL = Array{Tv, 1}(undef, 2 * nspecies + nparams)
    YK = Array{Tv, 1}(undef, nspecies)

    VKL = unknowns(edge, UKL)
    if nparams > 0
        UKL[(2 * nspecies + 1):end] .= params
    end

    for item in edgebatch(system.assembly_data)
        for iedge in edgerange(system.assembly_data, item)
            _fill!(edge, system.assembly_data, iedge, item)
            @views UKL[1:nspecies] .= U[:, edge.node[1]]
            @views UKL[(nspecies + 1):(2 * nspecies)] .= U[:, edge.node[2]]
            YK .= zero(Tv)
            func!(YK, VKL, edge, data)
            for ispec in 1:nspecies
                # An edge reaction contributes to both endpoint
                # residuals, hence T_K+T_L rather than the flux
                # difference T_K-T_L.
                integral[ispec] += edge.fac * YK[ispec] * (T[edge.node[1]] + T[edge.node[2]])
            end
        end
    end
    return integral
end


############################################################################
"""
    integrate_stdy(system, T, U; kwargs...)

Calculate  steady state contribution ``I_j(T,u) - I_r(T,u)``  to test function
integral   ``∫_Γ T \\vec j(u) ⋅ \\vec n dω`` for a given timestep solution.
See [the time step `integrate` method](@ref VoronoiFVM.integrate(::VoronoiFVM.AbstractSystem,::Any, ::AbstractMatrix{Tv},::AbstractMatrix{Tv}, ::Any; kwargs...) where {Tv}).

Used for impedance calculations.
"""
function integrate_stdy(system::AbstractSystem, T::Vector{Tv}, U::AbstractArray{Tu, 2}; kwargs...) where {Tu, Tv}

    I_react = integrate_TxFunc(system, T, system.physics.reaction, U; kwargs...)
    I_src = integrate_TxSrc(system, T, system.physics.source; kwargs...)
    I_flux = integrate_∇TxFlux(system, T, system.physics.flux, U; kwargs...)

    I = I_flux + I_react - I_src

    if system.physics.edgereaction != nofunc
        I += integrate_TxEdgefunc(system, T, system.physics.edgereaction, U; kwargs...)
    end
    return I
end

############################################################################
"""
    integrate_tran(system, T, U; kwargs...)

Calculate  storage term contribution to test function integral. Used for impedance calculations.
"""
function integrate_tran(system::AbstractSystem, T::Vector{Tv}, U::AbstractArray{Tu, 2}; kwargs...) where {Tu, Tv}
    return I_stor = integrate_TxFunc(system, T, system.physics.storage, U; kwargs...)
end
