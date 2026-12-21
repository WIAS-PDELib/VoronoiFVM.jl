module test_sparse_solution

using Test
using SparseArrays: SparseMatrixCSC, sparse, spzeros
using LinearAlgebra: Diagonal
using VoronoiFVM
using VoronoiFVM: SparseSolutionArray, DenseSolutionArray, SystemState, dofs

function test_array_operations()
    # Empty columns, noncontiguous species, explicit zero and active NaN values.
    colptr, rowval = [1, 4, 4, 4, 5], [1, 64, 256, 1]
    for T in (Float64, ComplexF64)
        matrix = SparseMatrixCSC(256, 4, copy(colptr), copy(rowval), T[0, NaN, 3, 4])
        source = SparseSolutionArray(matrix)
        shared = similar(source)
        separate = SparseSolutionArray(copy(source.u))
        history = VoronoiFVM.NewtonSolverHistory()
        shared.history = history
        columns, rows = copy(source.u.colptr), copy(source.u.rowval)
        @test source.u.colptr === shared.u.colptr
        @test source.u.colptr !== separate.u.colptr
        for dest in (shared, separate)
            @test copyto!(dofs(dest), dofs(source)) === dofs(dest)
            @test isequal(dofs(dest), dofs(source))
            @test dest.u.colptr == columns
            @test dest.u.rowval == rows
            @test fill!(dofs(dest), 2) === dofs(dest)
            @test all(==(2), dofs(dest))
            @test isnan(dest[2, 1])
            dest[2, 1] = 17
            @test isnan(dest[2, 1])
            @test dofs(dest) !== dofs(source)
            @test isequal(dofs(source), T[0, NaN, 3, 4])
            value = T <: Complex ? 3 + 2im : 3
            @test fill!(dest, value) === dest
            @test all(==(value), dofs(dest))
            @test dest.u.colptr == columns
            @test dest.u.rowval == rows
            @test isnan(dest[1, 2])
        end
        @test isequal(dofs(source), T[0, NaN, 3, 4])
        @test shared.history === history
        @test isnothing(separate.history)
        @test copyto!(dofs(source), dofs(source)) === dofs(source)
        @test isequal(dofs(source), T[0, NaN, 3, 4])

        # Public broadcasts keep rectangular indexing and ignored inactive writes.
        shared .= source
        @test isequal(dofs(shared), dofs(source))
        shared .= 5
        @test all(==(5), dofs(shared))
        @test isnan(shared[1, 2])
        @test shared.u.colptr == columns
        @test shared.u.rowval == rows
    end

    # Public array copies retain coordinate-based semantics for different layouts.
    source = SparseSolutionArray(sparse([1, 64], [1, 2], [2.0, 3.0], 256, 3))
    for matrix in (
            sparse([64, 256], [1, 2], [5.0, 6.0], 256, 3),
            sparse([1, 64], [1, 3], [5.0, 6.0], 256, 3),
            spzeros(256, 3),
        )
        dest = SparseSolutionArray(matrix)
        expected = copy(dest)
        expected .= source
        @test copyto!(dest, source) === dest
        @test isequal(dofs(dest), dofs(expected))
        @test dest.u.colptr == expected.u.colptr
        @test dest.u.rowval == expected.u.rowval
    end
    empty = SparseSolutionArray(spzeros(256, 3))
    @test fill!(dofs(empty), 1.0) === dofs(empty)
    @test fill!(empty, 2.0) === empty
    @test copyto!(empty, copy(empty)) === empty
    @test isempty(dofs(empty))
    @test isnan(empty[1, 1])

    # Converting copies and arithmetic retain their existing value semantics.
    integer = SparseSolutionArray(sparse([1, 64], [1, 2], [0, 0], 256, 3))
    @test copyto!(integer, source) === integer
    @test dofs(integer) == [2, 3]
    @test fill!(integer, 7.0) === integer
    @test dofs(integer) == [7, 7]
    @test_throws InexactError fill!(integer, 0.5)
    @test dofs(integer) == [7, 7]
    @test dofs(source + source) == [4, 6]
    @test isempty(dofs(source - source))
    return nothing
end

function test_interpolation()
    for wrap in (identity, SparseSolutionArray)
        left = wrap(sparse([1, 64], [1, 3], [0.0, 4.0], 256, 3))
        # Snapshots can have independent index arrays with the same DOF layout.
        right = copy(left)
        dofs(right) .= [4, 8]
        sol = TransientSolution([left, right], [0.0, 1.0])
        result = sol(0.25)
        @test dofs(result) ≈ [1, 5]
        @test dofs(left) == [0, 4]
        @test dofs(right) == [4, 8]
        @test dofs(result) !== dofs(left)
        @test dofs(result) !== dofs(right)
        @test sol(0.0) === left
        @test dofs(sol(1.0)) == dofs(right)
        @test sol(-1.0) === nothing
    end
    for wrap in (identity, DenseSolutionArray)
        left, right = wrap(zeros(2, 3)), wrap(fill(4.0, 2, 3))
        sol = TransientSolution([left, right], [0.0, 1.0])
        @test all(==(1.0), dofs(sol(0.25)))
        @test all(iszero, dofs(left))
        @test all(==(4.0), dofs(right))
    end
    return nothing
end

function test_assembly_and_solve(assembly, unknown_storage, high)
    bulk = (1, high)
    boundary = high + 1
    function reaction!(f, u, node, data)
        for i in bulk
            f[i] = parameters(u)[1] * (u[i] - 2)
        end
        return nothing
    end
    function breaction!(f, u, node, data)
        f[boundary] = parameters(u)[1] * (u[boundary] - 2)
        return nothing
    end
    bstorage!(f, u, node, data) = (f[boundary] = u[boundary])
    sys = VoronoiFVM.System(
        [0.0, 0.5, 1.0]; species = collect(bulk), reaction = reaction!,
        breaction = breaction!, bstorage = bstorage!, nparams = 1,
        assembly, unknown_storage, matrixtype = :sparse,
    )
    enable_boundary_species!(sys, boundary, [1, 2])
    state = SystemState(sys; params = [2.0])
    u, old = unknowns(sys; inival = 3.0), unknowns(sys; inival = 1.0)
    expected_residual = unknowns(sys; inival = 2.0)
    expected_parameter = unknowns(sys)
    diagonal = unknowns(sys; inival = 1.0)
    for (node, weight) in enumerate((0.25, 0.5, 0.25)), i in bulk
        expected_residual[i, node] = 10 * weight
        expected_parameter[i, node] = weight
        diagonal[i, node] = 6 * weight
    end
    for node in (1, 3)
        expected_residual[boundary, node] = 10
        expected_parameter[boundary, node] = 1
        diagonal[boundary, node] = 6
    end
    # Poison both outputs before each evaluation to exercise all reset paths.
    for _ in 1:3
        fill!(dofs(state.residual), NaN)
        fill!(dofs(state.dudp[1]), NaN)
        VoronoiFVM.eval_and_assemble(
            sys, u, old, state.residual, state.matrix, state.generic_matrix,
            state.dudp, 0.25, 0.25, 0.0, state.data, state.params;
            workspaces = VoronoiFVM.assembly_workspaces!(state),
        )
        @test dofs(state.residual) ≈ dofs(expected_residual)
        @test dofs(state.dudp[1]) ≈ dofs(expected_parameter)
        @test Matrix(state.matrix) ≈ Diagonal(dofs(diagonal))
    end
    stationary = solve!(state; inival = u, params = [2.0], verbose = "")
    for node in 1:3, i in bulk
        @test stationary[i, node] ≈ 2
        @test u[i, node] == 3
    end
    @test stationary[boundary, 1] ≈ 2
    @test stationary[boundary, 3] ≈ 2

    control = SolverControl(; verbose = "")
    fixed_timesteps!(control, 0.1)
    transient = solve!(state; inival = u, params = [2.0], times = [0.0, 0.1, 0.2], control)
    for (step, snapshot) in enumerate(transient.u)
        expected = 2 + 1 / 1.2^(step - 1)
        for node in 1:3, i in bulk
            @test snapshot[i, node] ≈ expected
        end
        @test snapshot[boundary, 1] ≈ expected
        @test snapshot[boundary, 3] ≈ expected
    end
    @test dofs(transient.u[1]) !== dofs(transient.u[end])
    @test dofs(transient.u[1]) !== dofs(u)
    @test dofs(stationary) !== dofs(u)
    if unknown_storage == :sparse
        @test isnan(stationary[boundary, 2])
        @test isnan(u[boundary, 2])
        @test num_dof(sys) == 8
    end
    return nothing
end

function runtests()
    @testset "F02: sparse solution operations" begin
        test_array_operations()
        test_interpolation()
        for assembly in (:cellwise, :edgewise), storage in (:dense, :sparse), high in (2, 64)
            test_assembly_and_solve(assembly, storage, high)
        end
    end
    return true
end

end
