module test_state
using VoronoiFVM
using VoronoiFVM: SystemState
using ExtendableGrids
using LinearAlgebra
using Test

flux(y, u, edge, data) = y[1] = u[1, 1] - u[1, 2]

function bcondition(y, u, bnode, data)
    boundary_robin!(y, u, bnode, region = 1, value = 0.0, factor = 0.1)
    boundary_dirichlet!(y, u, bnode, region = 2, value = 1.0)
    return nothing
end

function main(; unknown_storage = :dense)
    g = simplexgrid(0:0.1:1)
    sys = VoronoiFVM.System(g; flux, bcondition, species = [1], unknown_storage)
    sol1 = solve(sys)

    # Solution and solution with state shall be the same
    state = VoronoiFVM.SystemState(sys)
    sol2 = solve!(state)
    @test sol1 ≈ sol2

    control = SolverControl()
    fixed_timesteps!(control, 0.025)


    # Allow initial values as result of previous time evolution
    tsol1 = solve(sys; inival = 0.0, times = (0, 0.1), control)
    tsol2 = solve(sys; inival = tsol1.u[end], times = (0.1, 0.2), control)
    tsol3 = solve(sys; inival = 0.0, times = [0.0, 0.1, 0.2], control)
    @test tsol3.u[end] ≈ tsol2.u[end]

    # Solution and solution with state shall be the same
    xsol1 = solve!(state; inival = 0.0, times = (0, 0.1), control)
    xsol2 = solve!(state; inival = tsol1.u[end], times = (0.1, 0.2), control)
    xsol3 = solve!(state; inival = 0.0, times = [0.0, 0.1, 0.2], control)
    @test xsol3.u[end] ≈ xsol2.u[end]
    @test xsol3.u[end] ≈ tsol3.u[end]
    return nothing

end

# Hashing and invalidation work independently of the SciML interface and do
# not alter the solution, assembly work arrays, or solver history.
function test_state_hash()
    for assembly in (:cellwise, :edgewise), unknown_storage in (:dense, :sparse)
        sys = VoronoiFVM.System(
            [0.0, 1.0]; species = [1], assembly, unknown_storage, nparams = 1,
            reaction = (f, u, node, data) -> (f[1] = parameters(u)[1] * u[1])
        )
        state = SystemState(sys; params = [1.0])
        u = VoronoiFVM.dofs(unknowns(sys; inival = 1.0))
        h = VoronoiFVM.state_hash(state, u, 0.0)
        @test h isa UInt64
        @test h == VoronoiFVM.state_hash(state, copy(u), 0.0)
        @test h == VoronoiFVM.state_hash(state, u, VoronoiFVM.ForwardDiff.Dual(0.0, 1.0))
        @test h != VoronoiFVM.state_hash(state, u, 1.0)
        u[1] = 2.0
        @test h != VoronoiFVM.state_hash(state, u, 0.0)
        u[1] = 1.0
        state.params[1] = 2.0
        @test h != VoronoiFVM.state_hash(state, u, 0.0)
        state.params[1] = 1.0
        @test h == VoronoiFVM.state_hash(state, u, 0.0)
        @test iszero(state.uhash)
        @test isnothing(state.history)

        state.uhash = h
        state.solution .= 2.0
        state.residual .= 3.0
        @test invalidate_state!(state) === state
        @test iszero(state.uhash)
        @test all(==(2.0), VoronoiFVM.dofs(state.solution))
        @test all(==(3.0), VoronoiFVM.dofs(state.residual))
        @test isnothing(state.history)
        @test h == VoronoiFVM.state_hash(state, u, 0.0)
    end
    return nothing
end

function runtests()
    main(; unknown_storage = :dense)
    main(; unknown_storage = :sparse)
    @testset "state hash and invalidation" begin
        test_state_hash()
    end
    return nothing
end
end
