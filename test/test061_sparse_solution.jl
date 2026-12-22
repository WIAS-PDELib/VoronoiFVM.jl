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
        expected = T[0, NaN, 3, 4]
        value = T <: Complex ? 3 + 2im : 3
        dest_ok = source.u.colptr === shared.u.colptr &&
            source.u.colptr !== separate.u.colptr
        for dest in (shared, separate)
            dest_ok &= copyto!(dofs(dest), dofs(source)) === dofs(dest)
            dest_ok &= isequal(dofs(dest), dofs(source))
            dest_ok &= dest.u.colptr == columns && dest.u.rowval == rows
            dest_ok &= fill!(dofs(dest), 2) === dofs(dest) && all(==(2), dofs(dest))
            dest_ok &= isnan(dest[2, 1])
            dest[2, 1] = 17
            dest_ok &= isnan(dest[2, 1]) && dofs(dest) !== dofs(source)
            dest_ok &= isequal(dofs(source), expected)
            dest_ok &= fill!(dest, value) === dest && all(==(value), dofs(dest))
            dest_ok &= dest.u.colptr == columns && dest.u.rowval == rows
            dest_ok &= isnan(dest[1, 2])
        end
        @test dest_ok
        broadcast_ok = isequal(dofs(source), expected) &&
            shared.history === history && isnothing(separate.history) &&
            copyto!(dofs(source), dofs(source)) === dofs(source) &&
            isequal(dofs(source), expected)
        shared .= source
        broadcast_ok &= isequal(dofs(shared), dofs(source))
        shared .= 5
        broadcast_ok &= all(==(5), dofs(shared)) && isnan(shared[1, 2]) &&
            shared.u.colptr == columns && shared.u.rowval == rows
        @test broadcast_ok
    end

    # Public array copies retain coordinate-based semantics for different layouts.
    source = SparseSolutionArray(sparse([1, 64], [1, 2], [2.0, 3.0], 256, 3))
    layouts_ok = true
    for matrix in (
            sparse([64, 256], [1, 2], [5.0, 6.0], 256, 3),
            sparse([1, 64], [1, 3], [5.0, 6.0], 256, 3),
            spzeros(256, 3),
        )
        dest = SparseSolutionArray(matrix)
        expected = copy(dest)
        expected .= source
        layouts_ok &= copyto!(dest, source) === dest
        layouts_ok &= isequal(dofs(dest), dofs(expected))
        layouts_ok &= dest.u.colptr == expected.u.colptr
        layouts_ok &= dest.u.rowval == expected.u.rowval
    end
    @test layouts_ok

    empty = SparseSolutionArray(spzeros(256, 3))
    @test fill!(dofs(empty), 1.0) === dofs(empty) &&
        fill!(empty, 2.0) === empty &&
        copyto!(empty, copy(empty)) === empty &&
        isempty(dofs(empty)) && isnan(empty[1, 1])

    # Converting copies and arithmetic retain their existing value semantics.
    integer = SparseSolutionArray(sparse([1, 64], [1, 2], [0, 0], 256, 3))
    inexact = try
        fill!(integer, 0.5)
        false
    catch error
        error isa InexactError
    end
    @test copyto!(integer, source) === integer &&
        dofs(integer) == [2, 3] &&
        fill!(integer, 7.0) === integer &&
        dofs(integer) == [7, 7] &&
        inexact &&
        dofs(integer) == [7, 7] &&
        dofs(source + source) == [4, 6] &&
        isempty(dofs(source - source))
    return nothing
end

function test_interpolation()
    sparse_ok = true
    for wrap in (identity, SparseSolutionArray)
        left = wrap(sparse([1, 64], [1, 3], [0.0, 4.0], 256, 3))
        # Snapshots can have independent index arrays with the same DOF layout.
        right = copy(left)
        dofs(right) .= [4, 8]
        sol = TransientSolution([left, right], [0.0, 1.0])
        result = sol(0.25)
        sparse_ok &= dofs(result) ≈ [1, 5]
        sparse_ok &= dofs(left) == [0, 4] && dofs(right) == [4, 8]
        sparse_ok &= dofs(result) !== dofs(left) && dofs(result) !== dofs(right)
        sparse_ok &= sol(0.0) === left && dofs(sol(1.0)) == dofs(right)
        sparse_ok &= sol(-1.0) === nothing
    end
    @test sparse_ok
    dense_ok = true
    for wrap in (identity, DenseSolutionArray)
        left, right = wrap(zeros(2, 3)), wrap(fill(4.0, 2, 3))
        sol = TransientSolution([left, right], [0.0, 1.0])
        dense_ok &= all(==(1.0), dofs(sol(0.25)))
        dense_ok &= all(iszero, dofs(left)) && all(==(4.0), dofs(right))
    end
    @test dense_ok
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
    assembly_ok = true
    for _ in 1:3
        fill!(dofs(state.residual), NaN)
        fill!(dofs(state.dudp[1]), NaN)
        VoronoiFVM.eval_and_assemble(
            sys, u, old, state.residual, state.matrix, state.generic_matrix,
            state.dudp, 0.25, 0.25, 0.0, state.data, state.params;
            workspaces = VoronoiFVM.assembly_workspaces!(state),
        )
        assembly_ok &= dofs(state.residual) ≈ dofs(expected_residual)
        assembly_ok &= dofs(state.dudp[1]) ≈ dofs(expected_parameter)
        assembly_ok &= Matrix(state.matrix) ≈ Diagonal(dofs(diagonal))
    end
    stationary = solve!(state; inival = u, params = [2.0], verbose = "")
    stationary_ok = stationary[boundary, 1] ≈ 2 && stationary[boundary, 3] ≈ 2
    for node in 1:3, i in bulk
        stationary_ok &= stationary[i, node] ≈ 2 && u[i, node] == 3
    end
    @test assembly_ok && stationary_ok

    control = SolverControl(; verbose = "")
    fixed_timesteps!(control, 0.1)
    transient = solve!(state; inival = u, params = [2.0], times = [0.0, 0.1, 0.2], control)
    transient_ok = true
    for (step, snapshot) in enumerate(transient.u)
        expected = 2 + 1 / 1.2^(step - 1)
        for node in 1:3, i in bulk
            transient_ok &= snapshot[i, node] ≈ expected
        end
        transient_ok &= snapshot[boundary, 1] ≈ expected
        transient_ok &= snapshot[boundary, 3] ≈ expected
    end
    transient_ok &= dofs(transient.u[1]) !== dofs(transient.u[end])
    transient_ok &= dofs(transient.u[1]) !== dofs(u)
    transient_ok &= dofs(stationary) !== dofs(u)
    if unknown_storage == :sparse
        transient_ok &= isnan(stationary[boundary, 2])
        transient_ok &= isnan(u[boundary, 2])
        transient_ok &= num_dof(sys) == 8
    end
    @test transient_ok
    return nothing
end

function runtests()
    @testset "F02: sparse solution operations" begin
        test_array_operations()
        test_interpolation()
        for (assembly, storage, high) in
            ((:cellwise, :dense, 2), (:edgewise, :sparse, 64))
            test_assembly_and_solve(assembly, storage, high)
        end
    end
    return true
end

end
