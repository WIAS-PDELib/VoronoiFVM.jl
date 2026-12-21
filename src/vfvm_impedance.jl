"""
$(TYPEDEF)

Abstract supertype for frequency-domain impedance systems.
"""
abstract type AbstractImpedanceSystem{Tv <: Number} end

"""
$(TYPEDEF)

Frequency-domain system data for an impedance calculation.

$(TYPEDFIELDS)
"""
mutable struct ImpedanceSystem{Tv} <: AbstractImpedanceSystem{Tv}
    """
    Nonzero values of the time-domain Jacobian at `U0`; reused to reset
    `matrix` for each frequency.
    """
    sysnzval::AbstractVector{Complex{Tv}}

    """
    Storage Jacobian `M`, contributing the term `iω*M`.
    """
    storderiv::AbstractMatrix{Tv}

    """
    Reusable complex matrix holding `A + iω*M` during a solve.
    """
    matrix::AbstractMatrix{Complex{Tv}}

    """
    Complex right-hand side representing the unit excitation.
    """
    F::AbstractMatrix{Complex{Tv}}

    """
    Stationary state at which the linearization was computed.
    """
    U0::AbstractMatrix{Tv}

    ImpedanceSystem{Tv}() where {Tv} = new()
end

"""
$(SIGNATURES)

Construct an impedance system by linearizing `system` at the steady state
`U0`.

`λ0` supplies the parameter value used during assembly when the system has
parameters; otherwise it is ignored. The current implementation passes
`params=[λ0]`, so it supports one parameter.
"""
function ImpedanceSystem(system::AbstractSystem{Tv, Tc, Ti}, U0::AbstractMatrix; λ0 = 0.0) where {Tv, Tc, Ti}
    U0 = solutionarray(U0)
    residual = copy(U0)

    if system.num_parameters > 0
        params = [λ0]
    else
        params = zeros(0)
    end
    state = SystemState(system)
    # Ensure that matrix contains the jacobian at U0
    # Moreover, here we use the fact that for large time step sizes,
    # the contribution from the time derivative (which should not belong to the
    # main part of the impedance matrix) is small. We also pass the steady state
    # value as the "old  timestep" value.
    # An advantage of this approach is the fact that this way, we get the
    # nonzero pattern for the iω term right (as opposite to passing Inf as time step size)
    eval_and_assemble(
        system, U0, U0, residual,
        state.matrix, state.generic_matrix, state.dudp,
        0.0, 1.0e30, 0.0, system.physics.data, params;
        workspaces = assembly_workspaces!(state),
    )

    impedance_system = ImpedanceSystem{Tv}()

    # catch the nonzero values of the system matrix
    impedance_system.sysnzval = complex(nonzeros(state.matrix))
    m, n = size(state.matrix)

    # initialize storage derivative with zero
    impedance_system.storderiv = spzeros(Tv, m, n)

    # create sparse matrix with the same nonzero pattern of original matrix
    impedance_system.matrix = SparseMatrixCSC(
        m, n,
        SparseArrays.getcolptr(state.matrix),
        SparseArrays.getrowval(state.matrix),
        copy(impedance_system.sysnzval)
    )
    impedance_system.U0 = U0

    # Initialize right hand side of impedance system
    impedance_system.F = unknowns(Complex{Float64}, system)

    matrix = impedance_system.matrix
    storderiv = impedance_system.storderiv
    F = impedance_system.F
    grid = system.grid

    physics = system.physics

    # Prepare calculation of derivative of the storage part
    data = physics.data
    node = Node(system)
    bnode = BNode(system)
    nspecies = num_species(system)

    UK = Array{Tv, 1}(undef, nspecies + system.num_parameters)
    if system.num_parameters > 0
        UK[(nspecies + 1):end] .= params
    end
    stor_eval = ResJacEvaluator(physics, data, :storage, UK, node, nspecies)
    bstor_eval = ResJacEvaluator(physics, data, :bstorage, UK, bnode, nspecies)

    F .= 0.0
    if system.num_parameters > 0
        F .-= state.dudp[1]
    end

    asm_res(idof, ispec) = nothing
    asm_param(idof, ispec, iparam) = nothing

    # Interior cell loop for building up storage derivative
    # Evaluate & differentiate storage term at U0
    for item in nodebatch(system.assembly_data)
        for inode in noderange(system.assembly_data, item)
            _fill!(node, system.assembly_data, inode, item)
            @views UK[1:nspecies] .= U0[:, node.index]
            evaluate!(stor_eval, UK)
            jac_stor = jac(stor_eval)
            # Sort it into storderiv matrix.
            function asm_jac(idof, jdof, ispec, jspec)
                return updateindex!(storderiv, +, jac_stor[ispec, jspec] * node.fac, idof, jdof)
            end
            assemble_res_jac(node, system, asm_res, asm_jac, asm_param)
        end
    end

    # Boundary face loop for building up storage derivative
    # and right hand side contribution from boundary condition
    if isnontrivial(bstor_eval)
        for item in nodebatch(system.boundary_assembly_data)
            for ibnode in noderange(system.boundary_assembly_data, item)
                _fill!(bnode, system.boundary_assembly_data, ibnode, item)
                @views UK[1:nspecies] .= U0[:, bnode.index]
                # Evaluate & differentiate storage term
                evaluate!(bstor_eval, UK)
                jac_bstor = jac(bstor_eval)
                K = bnode.index
                function asm_jac(idof, jdof, ispec, jspec)
                    return updateindex!(storderiv, +, jac_bstor[ispec, jspec] * bnode.fac, idof, jdof)
                end
                assemble_res_jac(bnode, system, asm_res, asm_jac, asm_param)
            end
        end
    end

    return impedance_system
end

"""
$(SIGNATURES)

Construct an impedance system with a unit periodic excitation of species
`excited_spec` on boundary region `excited_bc`.

The steady-state linearization and storage derivative are the same as for
`ImpedanceSystem(system,U0)`; this constructor additionally adds the
boundary excitation to `F`.
"""
function ImpedanceSystem(system::AbstractSystem{Tv, Tc, Ti}, U0::AbstractMatrix, excited_spec, excited_bc) where {Tv, Tc, Ti}
    impedance_system = ImpedanceSystem(system, U0)
    bnode = BNode(system)
    nspecies = num_species(system)
    F = impedance_system.F

    for item in nodebatch(system.boundary_assembly_data)
        for ibnode in noderange(system.boundary_assembly_data, item)
            _fill!(bnode, system.boundary_assembly_data, ibnode, item)

            # Set right hand side for excited boundary conditions
            # We don't need to put the penalty term to storderiv
            # as it is already in the main part of the matrix
            if bnode.region == excited_bc
                for ispec in 1:nspecies
                    if ispec != excited_spec
                        continue
                    end
                    idof = dof(F, ispec, bnode.index)
                    if idof > 0
                        fac = system.boundary_factors[ispec, bnode.region]
                        if fac == Dirichlet(Tv)
                            F[ispec, bnode.index] += fac
                        else
                            F[ispec, bnode.index] += fac * bnode.fac
                        end
                    end
                end
            end
        end
    end

    return impedance_system
end

"""
$(SIGNATURES)

Return a solution array initialized as a copy of the excitation
right-hand side `F`. [`solve!`](@ref) overwrites its degree-of-freedom values
with the harmonic solution.
"""
unknowns(impedance_system::ImpedanceSystem{Tv}) where {Tv} = copy(impedance_system.F)

"""
$(SIGNATURES)

Solve the impedance system at angular frequency `ω` and store the harmonic
solution in the degree-of-freedom values of `UZ`.

The reused matrix is reset from `sysnzval`, then the frequency-dependent
storage contribution `iω*storderiv` is added before an LU solve of
`(A + iω*M) UZ = F`.
"""
function CommonSolve.solve!(UZ::AbstractMatrix{Complex{Tv}}, impedance_system::ImpedanceSystem{Tv}, ω) where {Tv}
    iω = ω * 1im
    matrix = impedance_system.matrix
    storderiv = impedance_system.storderiv
    # Reset the matrix nonzero values to the time-domain Jacobian and
    # add the frequency-dependent storage contribution. This assumes that
    # storderiv does not introduce entries outside the existing sparsity
    # pattern.
    nzval = nonzeros(matrix)
    nzval .= impedance_system.sysnzval

    rowval = storderiv.rowval
    colptr = storderiv.colptr
    inzval = storderiv.nzval

    for i in 1:(length(colptr) - 1)
        for k in colptr[i]:(colptr[i + 1] - 1)
            j = rowval[k]
            updateindex!(matrix, +, inzval[k] * iω, j, i)
        end
    end

    lufact = LinearAlgebra.lu(matrix)
    return ldiv!(dofs(UZ), lufact, dofs(impedance_system.F))
end

"""
$(SIGNATURES)

Compute the sparse Jacobian of a measurement functional at the steady state
`U0`.

`measurement_functional(out,U)` is an in-place function of all degrees of
freedom and should write its scalar result to `out[1]`. The current
implementation allocates `out` with the same length as `dofs(U0)`; sparse
Jacobian detection is used and structural zeros are dropped from the result.

Typical measurement functionals are test-function integrals.
"""
function measurement_derivative(system::AbstractSystem, measurement_functional, U0)
    input = dofs(U0)
    output = similar(input)
    backend = AutoSparse(
        AutoForwardDiff();
        sparsity_detector = TracerSparsityDetector(),
        coloring_algorithm = GreedyColoringAlgorithm()
    )
    jac_prep = prepare_jacobian(measurement_functional, output, backend, input)
    jac = similar(sparsity_pattern(jac_prep), Float64)
    DifferentiationInterface.jacobian!(measurement_functional, output, jac, jac_prep, backend, input)

    # Drop any zero entries
    dropzeros!(jac)

    return jac
end

"""
    impedance(impedance_system, ω, U0, dmeas_stdy, dmeas_tran)

Calculate the impedance at angular frequency `ω`.

`dmeas_stdy` and `dmeas_tran` are the measurement-functional derivatives for
the stationary and transient contributions. The harmonic solution `UZ` is
obtained from `impedance_system`, and the result is

If
`z = (dmeas_stdy*dofs(UZ))[1] + iω*(dmeas_tran*dofs(UZ))[1]`,
the returned impedance is `1/z`.

`U0` is currently unused and retained for API compatibility; the stationary
state is already stored in `impedance_system`.
"""
function impedance(
        impedance_system::ImpedanceSystem, # frequency domain system
        ω,    # frequency
        U0,  # steady state slution
        dmeas_stdy, # Derivative of steady state part of measurement functional
        dmeas_tran
    )
    iω = 1im * ω
    # solve impedance system
    UZ = unknowns(impedance_system)
    solve!(UZ, impedance_system, ω)

    # obtain measurement in frequency  domain
    m_stdy = dmeas_stdy * dofs(UZ)
    m_tran = dmeas_tran * dofs(UZ)

    # Calculate complex measurement
    z = m_stdy[1] + iω * m_tran[1]

    return 1 / z
end

"""
$(SIGNATURES)

Deprecated. Return the reciprocal of [`impedance`](@ref).

The excitation arguments `excited_spec`, `excited_bc`, and `excited_bcval`
are ignored; the excitation is already encoded in `impedance_system`.

!!! warning
   Use [`impedance`](@ref), which returns the impedance itself.
"""
function freqdomain_impedance(
        impedance_system::ImpedanceSystem, # frequency domain system
        ω,    # frequency
        U0,  # steady state slution
        excited_spec, excited_bc, excited_bcval,
        dmeas_stdy, # Derivative of steady state part of measurement functional
        dmeas_tran
    )
    z = impedance(impedance_system, ω, U0, dmeas_stdy, dmeas_tran)
    return 1 / z
end
