module test_todolist

using Test
using VoronoiFVM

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

function runtests()
    @testset "C01: edge-reaction Jacobian" begin
        test_c01()
    end
    return true
end

end
