module test_todolist

using Test
using VoronoiFVM

function assemble!(state, u, uold; params = state.params, tstep = 1.0)
    VoronoiFVM.eval_and_assemble(
        state.system, u, uold, state.residual, state.matrix,
        state.generic_matrix, state.dudp, 0.0, tstep, 0.0, state.data, params
    )
    return copy(VoronoiFVM.dofs(state.residual))
end

function test_c01()
    function edgereaction!(f, u, edge, data)
        f[1] = 2 * u[1, 1] + 3 * u[2, 1] + 5 * u[1, 2] + 7 * u[2, 2]
        f[2] = 11 * u[1, 1] + 13 * u[2, 1] + 17 * u[1, 2] + 19 * u[2, 2]
        return nothing
    end
    expected = [
        2 3 5 7
        11 13 17 19
        2 3 5 7
        11 13 17 19
    ]
    for assembly in (:cellwise, :edgewise), unknown_storage in (:dense, :sparse)
        sys = VoronoiFVM.System(
            [0.0, 1.0]; species = [1, 2], edgereaction = edgereaction!,
            assembly, unknown_storage
        )
        u = unknowns(sys)
        VoronoiFVM.dofs(u) .= 1:4
        residual, matrix = evaluate_residual_and_jacobian(sys, u)
        @test Matrix(matrix) == expected
        @test VoronoiFVM.dofs(residual) ≈ expected * VoronoiFVM.dofs(u)
    end
    return nothing
end

function test_c02()
    function bstorage!(f, u, node, data)
        p = parameters(u)[1]
        for i in eachindex(f)
            f[i] = p * i * u[i]^2
        end
        return nothing
    end
    for assembly in (:cellwise, :edgewise), unknown_storage in (:dense, :sparse), nspec in (1, 2)
        sys = VoronoiFVM.System(
            [0.0, 1.0]; species = collect(1:nspec), bstorage = bstorage!,
            nparams = 1, assembly, unknown_storage
        )
        state = VoronoiFVM.SystemState(sys; params = [5.0])
        u = unknowns(sys; inival = 3.0)
        uold = unknowns(sys; inival = 2.0)
        expected = [0.5 + 25 * i for i in 1:nspec, j in 1:2]
        @test assemble!(state, u, uold) ≈ vec(expected)
        @test all(iszero, assemble!(state, u, u))
    end
    return nothing
end

function runtests()
    @testset "C01: edge-reaction Jacobian" begin
        test_c01()
    end
    @testset "C02: boundary-storage parameters" begin
        test_c02()
    end
    return true
end

end
