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

function parameter_derivatives(state, u, uold; tstep = 0.25)
    assemble!(state, u, uold; tstep)
    actual = hcat([copy(VoronoiFVM.dofs(du)) for du in state.dudp]...)
    finite_difference = similar(actual)
    h = 1.0e-6
    for j in eachindex(state.params)
        plus = copy(state.params)
        minus = copy(state.params)
        plus[j] += h
        minus[j] -= h
        finite_difference[:, j] .= (
            assemble!(state, u, uold; params = plus, tstep) -
                assemble!(state, u, uold; params = minus, tstep)
        ) / (2 * h)
    end
    @test actual ≈ finite_difference rtol = 1.0e-8 atol = 1.0e-7
    return actual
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

function test_c03_storage()
    function storage!(f, u, node, data)
        p = parameters(u)
        f[1] = p[1] * u[1]^2 + p[2] * u[2]
        f[2] = p[2] * u[2]^2 + p[1] * u[1]
        return nothing
    end
    difference = [8 2; 2 12; 21 3; 3 27]
    for assembly in (:cellwise, :edgewise), unknown_storage in (:dense, :sparse), callback in (:storage, :bstorage)
        physics = NamedTuple{(callback,)}((storage!,))
        sys = VoronoiFVM.System(
            [0.0, 1.0]; species = [1, 2], nparams = 2,
            assembly, unknown_storage, physics...
        )
        state = VoronoiFVM.SystemState(sys; params = [2.0, 3.0])
        u = unknowns(sys)
        uold = unknowns(sys)
        VoronoiFVM.dofs(u) .= [3.0, 4.0, 5.0, 6.0]
        VoronoiFVM.dofs(uold) .= [1.0, 2.0, 2.0, 3.0]
        weight = callback == :storage ? 0.5 : 1.0
        @test parameter_derivatives(state, u, uold) ≈ 4 * weight * difference
        @test all(iszero, assemble!(state, u, u))
        @test all(du -> all(iszero, VoronoiFVM.dofs(du)), state.dudp)
        @test all(iszero, parameter_derivatives(state, u, uold; tstep = Inf))
    end
    return nothing
end

function test_c03_outflow()
    function boutflow!(f, u, edge, data)
        p = parameters(u)
        f[1] = p[1] * u[1, 1] + p[2] * u[2, 2]
        f[2] = p[2] * u[2, 1] + p[1] * u[1, 2]
        return nothing
    end
    for assembly in (:cellwise, :edgewise), unknown_storage in (:dense, :sparse), region in (1, 2)
        sys = VoronoiFVM.System(
            [0.0, 1.0]; species = [1, 2], nparams = 2,
            boutflow = boutflow!, outflowboundaries = [region],
            assembly, unknown_storage
        )
        state = VoronoiFVM.SystemState(sys; params = [2.0, 3.0])
        u = unknowns(sys)
        VoronoiFVM.dofs(u) .= 1:4
        expected = zeros(4, 2)
        if region == 1
            expected[1:2, :] .= [1 4; 3 2]
        else
            expected[3:4, :] .= [-1 -4; -3 -2]
        end
        @test parameter_derivatives(state, u, u; tstep = Inf) ≈ expected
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
    @testset "C03: storage parameter derivatives" begin
        test_c03_storage()
    end
    @testset "C03: outflow parameter derivatives" begin
        test_c03_outflow()
    end
    return true
end

end
