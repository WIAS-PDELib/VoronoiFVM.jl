module test_fixes

using Test
using VoronoiFVM
using OrdinaryDiffEqRosenbrock: Rosenbrock23
using ExtendableGrids: simplexgrid, partition, PlainMetisPartitioning
import Metis

function assemble!(state, u, uold; params = state.params, tstep = 1.0)
    VoronoiFVM.eval_and_assemble(
        state.system, u, uold, state.residual, state.matrix,
        state.generic_matrix, state.dudp, 0.0, tstep, 0.0, state.data, params;
        workspaces = VoronoiFVM.assembly_workspaces!(state),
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
    return actual, finite_difference
end

# C01: Verify that edge reactions assemble consistently with the same
# nonsymmetric signs in residual and Jacobian for all assembly/storage modes.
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

# C02: Check that old boundary storage values preserve both species values
# and parameters, avoiding parameter-tail corruption or shape errors.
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

# C03 (storage): Compare assembled parameter derivatives with finite
# differences for bulk and boundary storage, including old-time terms.
function test_c03_storage()
    function storage!(f, u, node, data)
        p = parameters(u)
        f[1] = p[1] * u[1]^2 + p[2] * u[2]
        f[2] = p[2] * u[2]^2 + p[1] * u[1]
        return nothing
    end
    difference = [8 2; 2 12; 21 3; 3 27]
    cases = (
        (:cellwise, :dense, :storage),
        (:cellwise, :sparse, :bstorage),
        (:edgewise, :dense, :bstorage),
        (:edgewise, :sparse, :storage),
    )
    for (assembly, unknown_storage, callback) in cases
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
        actual, finite_difference = parameter_derivatives(state, u, uold)
        @test actual ≈ finite_difference rtol = 1.0e-8 atol = 1.0e-7
        @test actual ≈ 4 * weight * difference
        @test all(iszero, assemble!(state, u, u)) &&
            all(du -> all(iszero, VoronoiFVM.dofs(du)), state.dudp)
        steady, steady_fd = parameter_derivatives(state, u, uold; tstep = Inf)
        @test all(iszero, steady) && all(iszero, steady_fd)
    end
    return nothing
end

# C03 (outflow): Check parameter derivatives and endpoint signs of outflow
# boundary contributions in both orientations and at steady state.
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
        actual, finite_difference = parameter_derivatives(state, u, u; tstep = Inf)
        @test actual ≈ finite_difference rtol = 1.0e-8 atol = 1.0e-7
        @test actual ≈ expected
    end
    return nothing
end

function scalar_system(; kwargs...)
    function reaction!(f, u, node, data)
        f[1] = u[1] - embedparam(node)
        return nothing
    end
    return VoronoiFVM.System(
        [0.0, 1.0]; species = [1], reaction = reaction!, is_linear = true, kwargs...
    )
end

# C04: Confirm that every target or embedding interval clips the step to its
# endpoint and to configured step-size bounds, including fixed-step mode.
function test_c04()
    cases = (
        (:dense, true, false),
        (:dense, false, true),
        (:sparse, true, true),
        (:sparse, false, false),
    )
    for (unknown_storage, transient, fixed) in cases
        steps = Float64[]
        control = SolverControl(
            verbose = "", Δu_opt = 100.0,
            Δt = 0.3, Δt_min = 0.01, Δt_max = 0.03,
            Δp = 0.3, Δp_min = 0.01, Δp_max = 0.03,
            post = function (u, uold, t, dt)
                dt > 0 && push!(steps, dt)
                return nothing
            end
        )
        if fixed
            fixed_timesteps!(control, 0.1)
            control.Δp = control.Δp_min = control.Δp_max = 0.1
        end
        targets = fixed ? [0.0, 0.05, 0.06, 0.2] : [0.0, 0.08, 0.081, 0.15]
        evolution = transient ? (; times = targets) : (; embed = targets)
        sys = scalar_system(; unknown_storage)
        sol = solve(sys; inival = transient ? 1.0 : 0.0, control, evolution...)
        @test sol.t[end] ≈ targets[end]
        @test all(t -> any(s -> isapprox(s, t), sol.t), targets)
        @test all(dt -> 0 < dt <= (fixed ? 0.1 : 0.03) + 1.0e-14, steps)
        expected = transient ? prod(dt -> 1 / (1 + dt), steps) : targets[end]
        @test all(isapprox.(sol.u[end], expected))
    end
    return nothing
end

# C05: Verify stored solution times and sampling callbacks use accepted
# timestamps and matching values for both store_all settings.
function test_c05()
    targets = [0.0, 0.2, 0.3]
    cases = (
        (:dense, true, false),
        (:dense, false, true),
        (:sparse, true, true),
        (:sparse, false, false),
    )
    for (unknown_storage, transient, store_all) in cases
        sample_times = Float64[]
        sample_values = Float64[]
        control = SolverControl(;
            verbose = "", store_all, Δu_opt = 100.0,
            Δt = 0.1, Δt_min = 0.1, Δt_max = 0.1,
            Δp = 0.1, Δp_min = 0.1, Δp_max = 0.1,
            sample = function (u, t)
                push!(sample_times, t)
                push!(sample_values, u[1, 1])
                return nothing
            end
        )
        sys = scalar_system(; unknown_storage)
        evolution = transient ? (; times = targets) : (; embed = targets)
        sol = solve(sys; inival = transient ? 1.0 : 0.0, control, evolution...)
        @test sol.t ≈ (store_all ? [0.0, 0.1, 0.2, 0.3] : targets)
        @test sample_times ≈ targets[2:end] &&
            sample_values ≈ (transient ? [1 / 1.1^2, 1 / 1.1^3] : targets[2:end])
        @test all(enumerate(sol.t)) do (i, t)
            expected = transient ? 1 / 1.1^round(Int, t / 0.1) : t
            all(isapprox.(sol.u[i], expected))
        end
    end
    return nothing
end

# C06: Check that rejected and failed trial steps never appear in accepted
# output, sampling callbacks, or histories, and that forced first steps work.
function test_c06()
    cases = (
        (:dense, true, false, :rejection, :first),
        (:dense, false, true, :exception, :partial),
        (:sparse, true, true, :exception, :after_target),
        (:sparse, false, false, :rejection, :partial),
        (:dense, true, true, :rejection, :after_target),
        (:sparse, false, false, :exception, :first),
    )
    for (unknown_storage, transient, store_all, failure, phase) in cases
        limit = phase == :first ? 0.0 : 0.15
        targets = phase == :first ? [0.0, 0.05] :
            phase == :partial ? [0.0, 0.3] : [0.0, 0.1, 0.3]
        sample_times = Float64[]
        accepted_times = Float64[]
        control = SolverControl(;
            verbose = "", store_all, handle_exceptions = true, log = true,
            Δt = 0.1, Δt_min = 0.1, Δt_max = 0.1,
            Δp = 0.1, Δp_min = 0.1, Δp_max = 0.1,
            delta = (sys, u, uold, t, dt) -> failure == :rejection && t > limit ? 1.0 : 0.0,
            pre = function (u, t)
                if failure == :exception && t > limit
                    u .= 1234.0
                    error("intentional trial failure")
                end
                return nothing
            end,
            post = function (u, uold, t, dt)
                dt > 0 && push!(accepted_times, t)
                return nothing
            end,
            sample = (u, t) -> push!(sample_times, t)
        )
        sys = scalar_system(; unknown_storage)
        evolution = transient ? (; times = targets) : (; embed = targets)
        sol = redirect_stdout(devnull) do
            solve(sys; inival = transient ? 1.0 : 0.0, control, evolution...)
        end
        expected_times = phase == :first ? [0.0] : [0.0, 0.1]
        expected_value = transient ? (phase == :first ? 1.0 : 1 / 1.1) :
            (phase == :first ? 0.0 : 0.1)
        @test sol.t == expected_times &&
            length(sol.u) == length(expected_times) &&
            all(diff(sol.t) .> 0) &&
            all(isapprox.(sol.u[end], expected_value))
        @test sample_times == (phase == :after_target ? [0.1] : Float64[]) &&
            accepted_times == expected_times[2:end] &&
            sol.history.times == (transient ? accepted_times : [0.0; accepted_times])
    end
    for (unknown_storage, transient) in
        ((:dense, true), (:dense, false), (:sparse, true), (:sparse, false))
        control = SolverControl(
            verbose = "", store_all = false, force_first_step = true,
            Δt = 0.1, Δt_min = 0.1, Δt_max = 0.1,
            Δp = 0.1, Δp_min = 0.1, Δp_max = 0.1,
            delta = (sys, u, uold, t, dt) -> 1.0
        )
        sys = scalar_system(; unknown_storage)
        evolution = transient ? (; times = [0.0, 0.05]) : (; embed = [0.0, 0.05])
        sol = solve(sys; inival = transient ? 1.0 : 0.0, control, evolution...)
        @test sol.t == [0.0, 0.05] &&
            all(isapprox.(sol.u[end], transient ? 1 / 1.05 : 0.05))
    end
    return nothing
end

# C16: Ensure initialization and solves use supplied time, embedding, params,
# and data, and store initialized Dirichlet values without mutating input data.
function test_c16()
    function bcondition!(f, u, node, data)
        p = parameters(u)
        parameter = isempty(p) ? -100.0 : p[1]
        value = VoronoiFVM.time(node) + 10 * embedparam(node) + parameter + data
        boundary_dirichlet!(f, u, node; species = 1, value)
        return nothing
    end
    function storage!(f, u, node, data)
        f[1] = u[1]
        f[2] = u[1] + u[2]
        return nothing
    end
    for unknown_storage in (:dense, :sparse)
        sys = VoronoiFVM.System(
            [0.0, 1.0]; species = [1, 2], nparams = 1, data = 1.0,
            bcondition = bcondition!, storage = storage!, is_linear = true,
            unknown_storage
        )
        state = VoronoiFVM.SystemState(sys; data = 3.0, params = [5.0])
        u = unknowns(sys)
        VoronoiFVM.evaluate_residual_and_jacobian!(
            state, u; t = 2.0, embed = 0.4, params = [5.0], init_dirichlet = true
        )
        @test all(isapprox.(u[1, :], 14.0)) &&
            all(iszero, u[2, :]) &&
            all(iszero, VoronoiFVM.dofs(state.residual))
        u .= 0
        residual, _ = evaluate_residual_and_jacobian(
            sys, u; t = 2.0, embed = 0.4, params = [5.0], init_dirichlet = true
        )
        @test all(isapprox.(u[1, :], 12.0)) && all(iszero, VoronoiFVM.dofs(residual))

        for targets in ([2.0], [2.0, 2.1])
            inival = unknowns(sys; inival = 0.0)
            sol = solve(
                sys; inival, times = targets, params = [3.0], data = 0.25,
                verbose = "", Δt = 0.1, Δt_min = 0.1, Δt_max = 0.1, Δu_opt = 100.0
            )
            @test sol.t == targets &&
                all(isapprox.(sol.u[1][1, :], 5.25)) &&
                all(iszero, sol.u[1][2, :]) &&
                all(isapprox.(sol.u[end][1, :], targets[end] + 3.25)) &&
                all(isapprox.(sol.u[end][2, :], targets[1] - targets[end])) &&
                all(iszero, VoronoiFVM.dofs(inival))
        end
    end
    sys = VoronoiFVM.System([0.0, 1.0]; species = [1])
    enable_boundary_species!(sys, 2, [1])
    inival = unknowns(sys; inival = 7.0)
    sol = solve(sys; inival, times = [2.0], verbose = "")
    @test sol.u[1][2, 1] == 7.0 && sol.u[1][2, 2] == 0.0 && inival[2, 2] == 7.0
    return nothing
end

# C07: Verify impedance storage linearization uses the actual state,
# parameters, and boundary geometry for nonlinear and boundary storage.
function test_c07()
    coefficient(u) = isempty(parameters(u)) ? 1.0 : parameters(u)[1]
    function storage!(f, u, node, data)
        p = coefficient(u)
        f[1] = p * u[1]^2 + u[2]
        f[2] = 3 * u[1] + p * u[2]^2
        return nothing
    end
    function bstorage!(f, u, node::VoronoiFVM.BNode, data)
        p = coefficient(u)
        f[1] = node.region * (p * u[1]^2 + 2 * u[2])
        f[2] = node.region * (3 * u[1] + u[2]^2)
        return nothing
    end
    values = [1.0 2.0 4.0; 3.0 5.0 7.0]
    volumes = [0.125, 0.5, 0.375]
    cases = (
        (:cellwise, :dense, false, false),
        (:cellwise, :sparse, true, true),
        (:edgewise, :dense, true, false),
        (:edgewise, :sparse, false, true),
    )
    for (assembly, unknown_storage, parameterized, boundary) in cases
        p = parameterized ? 2.5 : 1.0
        sys = VoronoiFVM.System(
            [0.0, 0.25, 1.0]; species = [1, 2], assembly, unknown_storage,
            nparams = parameterized ? 1 : 0, reaction = (f, u, node, data) -> (f .= u),
            storage = storage!, bstorage = boundary ? bstorage! : VoronoiFVM.nofunc
        )
        u = unknowns(sys)
        u .= values
        expected = zeros(6, 6)
        for i in 1:3
            indices = (2 * i - 1):(2 * i)
            expected[indices, indices] .= volumes[i] .* [
                2 * p * values[1, i] 1
                3 2 * p * values[2, i]
            ]
            if boundary && i != 2
                region = i == 1 ? 1 : 2
                expected[indices, indices] .+= region .* [
                    2 * p * values[1, i] 2
                    3 2 * values[2, i]
                ]
            end
        end
        first_matrix = Matrix(VoronoiFVM.ImpedanceSystem(sys, u; λ0 = p).storderiv)
        second_matrix = Matrix(VoronoiFVM.ImpedanceSystem(sys, u; λ0 = p).storderiv)
        @test first_matrix ≈ expected && second_matrix ≈ expected && u == values
    end
    for assembly in (:cellwise, :edgewise), unknown_storage in (:dense, :sparse)
        sys = VoronoiFVM.System(
            [0.0, 1.0]; species = [1], assembly, unknown_storage,
            storage = (f, u, node, data) -> (f[1] = (u[1] - 3)^2)
        )
        u = unknowns(sys; inival = 3.0)
        @test all(iszero, VoronoiFVM.ImpedanceSystem(sys, u).storderiv)
    end
    return nothing
end

# C08: Check nonsymmetric impedance storage is not transposed and harmonic
# solves preserve matrix sparsity structure across repeated frequencies.
function test_c08()
    function storage!(f, u, node, data)
        f[1] = u[1] + 2 * u[2]
        f[2] = 3 * u[2]
        return nothing
    end
    function reaction!(f, u, node, data)
        f[1] = 4 * u[1]
        f[2] = 5 * u[2]
        return nothing
    end
    for assembly in (:cellwise, :edgewise), unknown_storage in (:dense, :sparse)
        sys = VoronoiFVM.System(
            [0.0, 0.25, 1.0]; species = [1, 2], assembly, unknown_storage,
            storage = storage!, reaction = reaction!
        )
        impedance_system = VoronoiFVM.ImpedanceSystem(sys, unknowns(sys))
        mass = zeros(6, 6)
        for (i, volume) in enumerate((0.125, 0.5, 0.375))
            indices = (2 * i - 1):(2 * i)
            mass[indices, indices] .= volume .* [1 2; 0 3]
        end
        @test Matrix(impedance_system.storderiv) ≈ mass
        stationary = Matrix(impedance_system.matrix)
        rowindices = copy(impedance_system.matrix.rowval)
        colpointers = copy(impedance_system.matrix.colptr)
        rhs = Float64.(1:6)
        VoronoiFVM.dofs(impedance_system.F) .= rhs
        u = unknowns(impedance_system)
        for frequency in (0.0, 0.5, 2.0)
            expected = stationary + im * frequency * mass
            expected_solution = expected \ rhs
            solve!(u, impedance_system, frequency)
            @test Matrix(impedance_system.matrix) ≈ expected &&
                VoronoiFVM.dofs(u) ≈ expected_solution &&
                expected * VoronoiFVM.dofs(u) ≈ rhs &&
                impedance_system.matrix.rowval == rowindices &&
                impedance_system.matrix.colptr == colpointers
        end
    end
    return nothing
end

# C09: Ensure unsuccessful linear solver return codes are rejected before
# accepting updates, while direct solvers with Default status remain accepted.
function test_c09()
    function flux!(f, u, edge, data)
        f[1] = u[1, 1] - u[1, 2]
        return nothing
    end
    function reaction!(f, u, node, data)
        f[1] = (1 + 10 * node[1]) * u[1]
        return nothing
    end
    function caught_exception(f)
        return redirect_stdout(devnull) do
            try
                f()
                nothing
            catch err
                err isa InterruptException && rethrow()
                err
            end
        end
    end
    failure_cases = (
        (:dense, false, false),
        (:dense, true, true),
        (:sparse, false, true),
        (:sparse, true, false),
    )
    for (unknown_storage, is_linear, handle_exceptions) in failure_cases
        sys = VoronoiFVM.System(
            [0.0, 0.5, 1.0]; species = [1], unknown_storage, is_linear,
            flux = flux!, reaction = reaction!
        )
        state = VoronoiFVM.SystemState(sys)
        VoronoiFVM.evaluate_residual_and_jacobian!(state, unknowns(sys; inival = 1.0))
        rhs = copy(VoronoiFVM.dofs(state.residual))
        problem = VoronoiFVM.LinearSolve.LinearProblem(VoronoiFVM.canonical_matrix(state.matrix), rhs)
        method = VoronoiFVM.LinearSolve.KrylovJL_GMRES()
        failed = VoronoiFVM.LinearSolve.solve(
            problem, method; maxiters = 1, abstol = 0.0, reltol = 1.0e-14, verbose = false
        )
        control = SolverControl(;
            verbose = "", handle_exceptions, method_linear = method, maxiters = 2,
            maxiters_linear = 1, abstol_linear = 0.0, reltol_linear = 1.0e-14
        )
        update = fill(1234.0, num_dof(sys))
        err = caught_exception() do
            VoronoiFVM._solve_linear!(
                update, state, NewtonSolverHistory(), control, method,
                state.matrix, rhs, false
            )
        end
        expected_error = handle_exceptions ? VoronoiFVM.LinearSolverError : ErrorException
        @test failed.retcode == VoronoiFVM.SciMLBase.ReturnCode.MaxIters &&
            !VoronoiFVM.SciMLBase.successful_retcode(failed) &&
            err isa expected_error &&
            (handle_exceptions || occursin("MaxIters", sprint(showerror, err))) &&
            all(==(1234.0), update)
        state = VoronoiFVM.SystemState(sys)
        VoronoiFVM.dofs(state.update) .= 1234.0
        err = caught_exception() do
            solve!(state; inival = 1.0, control)
        end
        @test err isa expected_error && all(==(1234.0), VoronoiFVM.dofs(state.update))
    end
    methods = (
        VoronoiFVM.LinearSolve.KrylovJL_GMRES(),
        VoronoiFVM.LinearSolve.UMFPACKFactorization(),
        VoronoiFVM.LinearSolve.SparspakFactorization(),
    )
    success_cases = (
        (:dense, false, methods[1]),
        (:dense, true, methods[2]),
        (:sparse, false, methods[3]),
        (:sparse, true, methods[1]),
        (:dense, false, methods[2]),
        (:sparse, true, methods[3]),
    )
    for (unknown_storage, is_linear, method) in success_cases
        sys = VoronoiFVM.System(
            [0.0, 0.5, 1.0]; species = [1], unknown_storage, is_linear,
            flux = flux!, reaction = reaction!
        )
        state = VoronoiFVM.SystemState(sys)
        solved = all((1.0, 2.0)) do inival
            u = solve!(
                state; inival, verbose = "", method_linear = method, maxiters_linear = 10,
                abstol_linear = 1.0e-12, reltol_linear = 1.0e-12
            )
            result = VoronoiFVM.LinearSolve.solve!(state.linear_cache)
            return all(x -> abs(x) < 1.0e-10, VoronoiFVM.dofs(u)) &&
                (
                VoronoiFVM.SciMLBase.successful_retcode(result) ||
                    result.retcode == VoronoiFVM.SciMLBase.ReturnCode.Default
            )
        end
        @test solved
    end
    return nothing
end

# C10: Verify SciML callbacks are forwarded through ODEProblem's callback
# keyword and invoked correctly for both System and SystemState targets.
function test_c10()
    S = VoronoiFVM.SciMLBase
    cases = (
        (:cellwise, :dense, false),
        (:edgewise, :sparse, true),
    )
    for (assembly, unknown_storage, use_state) in cases
        sys = VoronoiFVM.System([0.0, 1.0]; species = [1], assembly, unknown_storage)
        target = use_state ? VoronoiFVM.SystemState(sys) : sys
        initial = unknowns(sys; inival = 1.0)
        calls = Ref(0)
        callback = S.DiscreteCallback(
            (u, t, integrator) -> t == 0.125,
            function (integrator)
                calls[] += 1
                integrator.u .= 2.0
                return nothing
            end
        )
        problem = S.ODEProblem(target, initial, (0.0, 0.25); callback)
        @test problem.problem_type !== callback
        @test haskey(problem.kwargs, :callback)
        if haskey(problem.kwargs, :callback)
            @test problem.kwargs[:callback] === callback
        end
        sol = solve(problem, Rosenbrock23(); tstops = [0.125], abstol = 1.0e-9, reltol = 1.0e-9)
        @test S.successful_retcode(sol)
        @test calls[] == 1
        @test sol.u[end] ≈ [2.0, 2.0]
        @test all(==(1.0), VoronoiFVM.dofs(initial))
        default_problem = S.ODEProblem(target, initial, (0.0, 0.25))
        default_sol = solve(default_problem, Rosenbrock23())
        @test S.successful_retcode(default_sol)
        @test default_sol.u[end] ≈ [1.0, 1.0]
    end
    return nothing
end

# C11: Check SciML residuals, Jacobians, and mass matrices honor state-specific
# data independently for different states sharing one underlying system.
function test_c11()
    function storage!(f, u, node, data)
        f[1] = data * u[1] + 2 * u[2]
        f[2] = 3 * u[1] + 2 * data * u[2]
        return nothing
    end
    function bstorage!(f, u, node, data)
        f[1] = node.region * data * u[1]
        f[2] = node.region * data * (u[1] + u[2])
        return nothing
    end
    values = [1.0 3.0; 2.0 4.0]
    cases = (
        (:cellwise, :dense, false),
        (:cellwise, :sparse, true),
        (:edgewise, :dense, true),
        (:edgewise, :sparse, false),
    )
    for (assembly, unknown_storage, boundary) in cases
        sys = VoronoiFVM.System(
            [0.0, 1.0]; species = [1, 2], assembly, unknown_storage, data = 1.0,
            reaction = (f, u, node, data) -> (f .= data .* u),
            storage = storage!, bstorage = boundary ? bstorage! : VoronoiFVM.nofunc
        )
        u = unknowns(sys)
        u .= values
        states = [VoronoiFVM.SystemState(sys; data = data) for data in (3.0, 7.0)]
        push!(states, similar(states[1]; data = 9.0))
        for state in states
            data = state.data
            f = VoronoiFVM.SciMLBase.ODEFunction(state; jacval = u)
            rhs = zeros(4)
            f(rhs, VoronoiFVM.dofs(u), state, 0.0)
            J = copy(VoronoiFVM.SparseArrays.SparseMatrixCSC(state.matrix))
            f.jac(J, VoronoiFVM.dofs(u), state, 0.0)
            expected = zeros(4, 4)
            for i in 1:2
                indices = (2 * i - 1):(2 * i)
                expected[indices, indices] .= 0.5 .* [data 2; 3 2 * data]
                if boundary
                    expected[indices, indices] .+= i * data .* [1 0; 1 1]
                end
            end
            @test rhs ≈ -0.5 * data .* vec(values) &&
                Matrix(J) ≈ Matrix(VoronoiFVM.LinearAlgebra.Diagonal(fill(-0.5 * data, 4))) &&
                Matrix(f.mass_matrix) ≈ expected &&
                Matrix(VoronoiFVM.mass_matrix(state)) ≈ expected &&
                sys.physics.data == 1.0
        end
        rhs = zeros(4)
        eval_rhs!(rhs, VoronoiFVM.dofs(u), states[1], 0.0)
        @test rhs ≈ -1.5 .* vec(values)
    end
    return nothing
end

# Helper for C12: evaluate RHS and Jacobian and check values plus whether
# assembly was reused or refreshed.
function check_sciml_cache(state, u, t, diagonal; forcing = zeros(length(u)), new_assembly = true)
    count = state.history.nd
    rhs = similar(u)
    eval_rhs!(rhs, u, state, t)
    J = copy(VoronoiFVM.SparseArrays.SparseMatrixCSC(state.matrix))
    eval_jacobian!(J, u, state, t)
    return rhs ≈ forcing - diagonal .* u &&
        Matrix(J) ≈ Matrix(VoronoiFVM.LinearAlgebra.Diagonal(-diagonal)) &&
        state.history.nd == count + Int(new_assembly)
end

# C12 (callbacks): Confirm an ODE callback changing state parameters triggers
# cache invalidation so subsequent RHS evaluations see the new parameters.
function test_c12_callbacks()
    S = VoronoiFVM.SciMLBase
    ok = true
    for unknown_storage in (:dense, :sparse)
        sys = VoronoiFVM.System(
            [0.0, 1.0]; species = [1], unknown_storage, nparams = 1,
            reaction = (f, u, node, data) -> (f[1] = parameters(u)[1] * u[1])
        )
        state = VoronoiFVM.SystemState(sys; params = [1.0])
        values = Vector{Float64}[]
        callback = S.DiscreteCallback(
            (u, t, integrator) -> t == 0.125,
            function (integrator)
                for p in (1.0, 3.0)
                    integrator.p.params[1] = p
                    rhs = similar(integrator.u)
                    eval_rhs!(rhs, integrator.u, integrator.p, integrator.t)
                    push!(values, rhs)
                end
                if isdefined(S, :derivative_discontinuity!)
                    S.derivative_discontinuity!(integrator, true)
                else
                    S.u_modified!(integrator, true)
                end
                return nothing
            end
        )
        problem = S.ODEProblem(state, unknowns(sys; inival = 1.0), (0.0, 0.25); callback)
        sol = solve(problem, Rosenbrock23(); tstops = [0.125], abstol = 1.0e-10, reltol = 1.0e-10)
        ok &= S.successful_retcode(sol) &&
            length(values) == 2 &&
            isapprox(values[2], 3 .* values[1]) &&
            isapprox(sol.u[end], fill(exp(-0.5), 2); rtol = 1.0e-7)
    end
    return ok
end

# C12: Verify SciML cache invalidation tracks state inputs such as u, time,
# params, data, and boundaries, including mixed solves, explicit invalidation,
# failed assembly, and repeated problem construction. New callbacks or geometry
# require a new state, rather than invalidating local preparations.
function test_c12()
    function reaction!(f, u, node, data)
        f[1] = (data[] * parameters(u)[1] + VoronoiFVM.time(node)) * u[1]
        return nothing
    end
    for (assembly, unknown_storage) in (
            (:cellwise, :dense), (:edgewise, :sparse),
        )
        sys = VoronoiFVM.System(
            [0.0, 1.0]; species = [1], assembly, unknown_storage, nparams = 1,
            data = Ref(1.0), reaction = reaction!, is_linear = true
        )
        state = VoronoiFVM.SystemState(sys; params = [1.0])
        initial = unknowns(sys; inival = 1.0)
        u = VoronoiFVM.dofs(initial)
        prepare_diffeq!(state, u, 0.0)
        @test state.history.nd == 1 &&
            check_sciml_cache(state, u, 0.0, fill(0.5, 2); new_assembly = false) &&
            check_sciml_cache(state, copy(u), 0.0, fill(0.5, 2); new_assembly = false)

        state.params[1] = 3.0
        params_ok = check_sciml_cache(state, u, 0.0, fill(1.5, 2)) &&
            check_sciml_cache(state, u, 0.0, fill(1.5, 2); new_assembly = false) &&
            check_sciml_cache(state, u, 2.0, fill(2.5, 2))
        u[1] = 4.0
        params_ok &= check_sciml_cache(state, u, 2.0, fill(2.5, 2))
        @test params_ok

        state.data[] = 2.0
        data_ok = VoronoiFVM.invalidate_state!(state) === state &&
            check_sciml_cache(state, u, 2.0, fill(4.0, 2))
        state.data = Ref(4.0)
        data_ok &= check_sciml_cache(state, u, 2.0, fill(7.0, 2))
        @test data_ok

        boundary_robin!(sys; species = 1, region = 1, factor = 2.0, value = 5.0)
        boundary_ok = check_sciml_cache(state, u, 2.0, [9.0, 7.0]; forcing = [5.0, 0.0])
        sys.boundary_values[1, 1] = 7.0
        boundary_ok &= check_sciml_cache(state, u, 2.0, [9.0, 7.0]; forcing = [7.0, 0.0])
        boundary_neumann!(sys, 1, 1, 0.0)
        boundary_ok &= check_sciml_cache(state, u, 2.0, fill(7.0, 2))
        @test boundary_ok

        fail = Ref(false)
        physics!(
            sys; reaction = function (f, u, node, data)
                fail[] && throw(DomainError(u[1], "intentional assembly failure"))
                f[1] = 2 * parameters(u)[1] * u[1]
                return nothing
            end
        )
        state = similar(state)
        prepare_diffeq!(state, u, 2.0)
        callback_ok = check_sciml_cache(state, u, 2.0, fill(3.0, 2); new_assembly = false)
        sys.grid[VoronoiFVM.ExtendableGrids.Coordinates] .*= 2.0
        update_grid!(sys)
        state = similar(state)
        prepare_diffeq!(state, u, 2.0)
        callback_ok &= check_sciml_cache(state, u, 2.0, fill(6.0, 2); new_assembly = false)
        @test callback_ok

        VoronoiFVM.evaluate_residual_and_jacobian!(
            state, initial; params = [8.0], t = 5.0
        )
        residual_ok = iszero(state.uhash) &&
            check_sciml_cache(state, u, 2.0, fill(6.0, 2))
        solved = solve!(state; inival = 1.0, params = state.params, verbose = "")
        residual_ok &= all(iszero, VoronoiFVM.dofs(solved)) &&
            iszero(state.uhash) &&
            check_sciml_cache(state, u, 2.0, fill(6.0, 2))
        @test residual_ok

        prepare_diffeq!(state, u, 2.0)
        reuse_ok = state.history.nd == 1 &&
            check_sciml_cache(state, u, 2.0, fill(6.0, 2); new_assembly = false)
        for _ in 1:2
            VoronoiFVM.SciMLBase.ODEProblem(state, initial, (2.0, 2.25))
            reuse_ok &= state.history.nd == 1 &&
                check_sciml_cache(state, u, 2.0, fill(6.0, 2); new_assembly = false)
        end
        @test reuse_ok

        fail[] = true
        invalidate_state!(state)
        err = try
            eval_rhs!(similar(u), u, state, 2.0)
            nothing
        catch exception
            exception
        end
        failure_ok = err isa DomainError && iszero(state.uhash)
        fail[] = false
        failure_ok &= check_sciml_cache(state, u, 2.0, fill(6.0, 2))
        @test failure_ok
    end
    @test test_c12_callbacks()
    return nothing
end

# C13: Check canonical and legacy generic-operator/sparsity keywords, conflict
# errors, and warnings or errors for unknown physics, solve, and control options.
function test_c13()
    function operator!(f, u, sys, data)
        f[1] = data * (2 * u[1] - u[2])
        f[2] = data * (3 * u[1] + 4 * u[2])
        return nothing
    end
    other_operator! = (f, u, sys, data) -> (f .= u)
    pattern_calls = Ref(0)
    function sparsity(sys)
        pattern_calls[] += 1
        return VoronoiFVM.SparseArrays.sparse(ones(2, 2))
    end
    other_sparsity = sys -> VoronoiFVM.SparseArrays.sparse(ones(2, 2))
    expected = [4.5 -2.0; 6.0 8.5]
    cases = (
        (:cellwise, :dense, :physics, false, false),
        (:cellwise, :sparse, :system, true, true),
        (:edgewise, :dense, :mutation, true, false),
        (:edgewise, :sparse, :physics, false, true),
    )
    for (assembly, unknown_storage, route, canonical, explicit_pattern) in cases
        operator_kw = canonical ? (; generic_operator = operator!) : (; generic = operator!)
        sparsity_kw = !explicit_pattern ? (;) :
            canonical ? (; generic_operator_sparsity = sparsity) : (; generic_sparsity = sparsity)
        callbacks = (;
            data = 2.0, reaction = (f, u, node, data) -> (f[1] = u[1]),
            source = (f, node, data) -> (f[1] = 2.0), operator_kw..., sparsity_kw...,
        )
        options = (; species = [1], assembly, unknown_storage, is_linear = true)
        sys = if route == :physics
            physics = VoronoiFVM.Physics(; callbacks...)
            VoronoiFVM.System(VoronoiFVM.ExtendableGrids.simplexgrid([0.0, 1.0]), physics; options...)
        elseif route == :system
            VoronoiFVM.System([0.0, 1.0]; callbacks..., options...)
        else
            physics!(VoronoiFVM.System([0.0, 1.0]; options...); callbacks...)
        end
        @test sys.physics.generic_operator === operator! &&
            sys.physics.generic_operator_sparsity === (explicit_pattern ? sparsity : VoronoiFVM.nofunc)
        pattern_calls[] = 0
        u = unknowns(sys)
        VoronoiFVM.dofs(u) .= [1.0, 2.0]
        residual, matrix, sol = redirect_stdout(devnull) do
            residual, matrix = evaluate_residual_and_jacobian(sys, u)
            sol = solve(sys; verbose = "")
            return residual, matrix, sol
        end
        @test Matrix(matrix) ≈ expected &&
            VoronoiFVM.dofs(residual) ≈ expected * [1.0, 2.0] .- 1.0 &&
            VoronoiFVM.dofs(sol) ≈ expected \ ones(2) &&
            pattern_calls[] == Int(explicit_pattern)
    end
    physics = @test_logs VoronoiFVM.Physics(;
        generic = operator!, generic_operator = operator!,
        generic_sparsity = sparsity, generic_operator_sparsity = sparsity
    )
    @test physics.generic_operator === operator! &&
        physics.generic_operator_sparsity === sparsity
    @test_throws ArgumentError VoronoiFVM.Physics(; generic = operator!, generic_operator = other_operator!)
    @test_throws ArgumentError VoronoiFVM.Physics(;
        generic_sparsity = sparsity, generic_operator_sparsity = other_sparsity
    )
    @test_logs (:warn, r"Unsupported.*Physics.*rection") VoronoiFVM.Physics(; rection = operator!)
    @test_logs (:warn, r"Unsupported.*Physics.*stoarge") VoronoiFVM.System(
        [0.0, 1.0]; species = [1], stoarge = operator!
    )
    sys = scalar_system()
    @test_logs (:warn, r"Unsupported.*Physics.*bconditon") physics!(sys; bconditon = operator!)
    sys = scalar_system()
    @test_logs (:warn, r"Unsupported.*solve!.*abstoll") solve(sys; verbose = "", abstoll = 1.0e-8)
    @test_logs solve(
        sys; verbose = "", control = SolverControl(), abstol = 1.0e-9, times = nothing, embed = nothing
    )
    @test_throws MethodError SolverControl(; abstoll = 1.0e-8)
    @test_logs VoronoiFVM.System([0.0, 1.0]; species = [1], bcondition = VoronoiFVM.nofunc)
    return nothing
end

# Generic callbacks can accumulate and leave entries untouched. Repeated
# assembly must not accumulate derivatives in the reused AD output.
function test_generic_operator_reset()
    function operator!(f, u, sys, data)
        f[1] += data * (2 * u[1] - u[2])
        f[2] += data * (-u[1] + 3 * u[2])
        return nothing
    end
    expected = 2 * [2.0 -1.0 0.0; -1.0 3.0 0.0; 0.0 0.0 0.0]
    for unknown_storage in (:dense, :sparse), legacy in (false, true),
            explicit_pattern in (false, true)
        operator = legacy ? (f, u, sys) -> operator!(f, u, sys, sys.physics.data) : operator!
        options = explicit_pattern ?
            (; generic_operator_sparsity = sys -> VoronoiFVM.SparseArrays.sparse(ones(3, 3))) : (;)
        sys = VoronoiFVM.System(
            [0.0, 0.5, 1.0]; species = [1], unknown_storage, data = 2.0,
            generic_operator = operator, options...
        )
        state = redirect_stdout(devnull) do
            if legacy
                @test_logs (:warn, r"deprecated") VoronoiFVM.SystemState(sys)
            else
                VoronoiFVM.SystemState(sys)
            end
        end
        u = unknowns(sys)
        values = VoronoiFVM.dofs(u)
        values .= [0.2, 0.4, 0.6]
        for _ in 1:4
            VoronoiFVM.evaluate_residual_and_jacobian!(state, u)
            @test Matrix(state.generic_matrix) ≈ expected
            @test Matrix(state.matrix) ≈ expected
            @test VoronoiFVM.dofs(state.residual) ≈ expected * values
        end
    end
    return nothing
end

# F01: Exercise every local callback with noncontiguous species IDs, parameter
# tails, partial result writes, and changing callback context.
function f01_node!(f, u, node, data)
    p = parameters(u)
    a = data[] + VoronoiFVM.time(node) + embedparam(node) + node.partition
    f[1] = (a + p[1]) * u[1]^2 + p[2] * u[16]
    if VoronoiFVM.time(node) < 1
        f[16] = 3 * u[1] + p[2] * u[16]^2
    end
    return nothing
end

function f01_reaction(scale)
    return function (f, u, node, data)
        f01_node!(f, u, node, data)
        f .*= scale
        return nothing
    end
end

function f01_source!(f, node, data)
    f[1] = data[] + VoronoiFVM.time(node) + embedparam(node) + node.partition
    if VoronoiFVM.time(node) < 1
        f[16] = 2 * data[]
    end
    return nothing
end

function f01_edge!(f, u, edge, data)
    p = parameters(u)
    a = data[] + VoronoiFVM.time(edge) + embedparam(edge) + edge.partition
    f[1] = (a + p[1]) * (u[1, 1]^2 - u[1, 2]^2) + p[2] * u[16, 2]
    if VoronoiFVM.time(edge) < 1
        f[16] = u[1, 1] + p[2] * (u[16, 1] - u[16, 2])
    end
    return nothing
end

function f01_assemble!(state, u, uold; t = 0.25, embed = 0.5, cached = true, data = state.data)
    (; system, residual, matrix, generic_matrix, dudp, params) = state
    workspaces = cached ? VoronoiFVM.assembly_workspaces!(state) :
        VoronoiFVM.AssemblyWorkspaces(system, eltype(u), data)
    VoronoiFVM.eval_and_assemble(
        system, u, uold, residual, matrix,
        generic_matrix, dudp, t, 0.75, embed, data, params;
        workspaces
    )
    return (;
        residual = copy(VoronoiFVM.dofs(residual)),
        matrix = Matrix(matrix),
        dudp = hcat([copy(VoronoiFVM.dofs(du)) for du in dudp]...),
    )
end

function f01_check_fresh(state, u, uold; kwargs...)
    actual = f01_assemble!(state, u, uold; kwargs...)
    fresh = f01_assemble!(state, u, uold; cached = false, kwargs...)
    ok = actual.residual ≈ fresh.residual &&
        actual.matrix ≈ fresh.matrix &&
        actual.dudp ≈ fresh.dudp
    return actual, ok
end

function test_f01()
    doc_for(T) = isdefined(Base.Docs, :_doc) ? Base.Docs._doc(T) : Base.Docs.doc(T)
    documented_types = (
        VoronoiFVM.CallbackWrapper,
        VoronoiFVM.NodeAssemblyWorkspace, VoronoiFVM.BoundaryNodeAssemblyWorkspace,
        VoronoiFVM.EdgeAssemblyWorkspace,
        VoronoiFVM.BoundaryEdgeAssemblyWorkspace,
        VoronoiFVM.AssemblyWorkspaces,
    )
    @test all(T -> !isnothing(doc_for(T)), documented_types)

    # Workspace contracts retain the original assembly-local names in explicit,
    # documented types.
    @test fieldnames(VoronoiFVM.CallbackWrapper) == (:callback, :geom, :data) &&
        :data ∉ fieldnames(VoronoiFVM.ResEvaluator) &&
        :data ∉ fieldnames(VoronoiFVM.ResJacEvaluator) &&
        fieldnames(VoronoiFVM.NodeAssemblyWorkspace) == (
        :node, :UK, :UKOld, :src_evaluator, :rea_evaluator,
        :stor_evaluator, :oldstor_evaluator,
    ) &&
        fieldnames(VoronoiFVM.BoundaryNodeAssemblyWorkspace) == (
        :bnode, :UK, :UKOld, :bsrc_evaluator, :brea_evaluator,
        :bstor_evaluator, :oldbstor_evaluator,
    ) &&
        fieldnames(VoronoiFVM.EdgeAssemblyWorkspace) == (
        :edge, :UKL, :flux_evaluator, :erea_evaluator, :outflow_evaluator,
    ) &&
        fieldnames(VoronoiFVM.BoundaryEdgeAssemblyWorkspace) == (
        :bedge, :UKL, :bflux_evaluator,
    )

    for (assembly, unknown_storage, partitioned) in (
            (:cellwise, :dense, false), (:edgewise, :sparse, true),
        )
        grid = simplexgrid(0.0:0.5:1.0, 0.0:0.5:1.0)
        if partitioned
            grid = partition(grid, PlainMetisPartitioning(; npart = 2); nodes = true, edges = true)
        end
        sys = VoronoiFVM.System(
            grid; species = [1, 16], assembly, unknown_storage, nparams = 2,
            data = Ref(1.0), source = f01_source!, reaction = f01_reaction(1.0),
            storage = f01_node!, flux = f01_edge!, edgereaction = f01_edge!,
            boutflow = f01_edge!, outflowboundaries = [1, 2],
            bsource = f01_source!, breaction = f01_node!, bstorage = f01_node!,
            bflux = f01_edge!
        )
        state = VoronoiFVM.SystemState(sys; params = [2.0, 3.0])
        lazy_ok = isnothing(state.assembly_workspaces)
        u, uold = unknowns(sys; inival = 0.75), unknowns(sys; inival = 0.25)
        actual, fresh_ok = f01_check_fresh(state, u, uold)
        work = state.assembly_workspaces
        (; src_evaluator, rea_evaluator) = first(work.nodes)
        source_wrapper = src_evaluator.fwrap
        reaction_wrapper = rea_evaluator.fwrap
        reaction_config = rea_evaluator.config
        contracts_ok = lazy_ok && fresh_ok &&
            source_wrapper isa VoronoiFVM.CallbackWrapper &&
            reaction_wrapper isa VoronoiFVM.CallbackWrapper &&
            source_wrapper.callback === sys.physics.source &&
            reaction_wrapper.callback === sys.physics.reaction &&
            source_wrapper.geom === first(work.nodes).node &&
            reaction_wrapper.geom === first(work.nodes).node &&
            source_wrapper.data === state.data &&
            reaction_wrapper.data === state.data &&
            work isa VoronoiFVM.AssemblyWorkspaces &&
            all(w -> w isa VoronoiFVM.NodeAssemblyWorkspace, work.nodes) &&
            all(w -> w isa VoronoiFVM.BoundaryNodeAssemblyWorkspace, work.bnodes) &&
            all(w -> w isa VoronoiFVM.EdgeAssemblyWorkspace, work.edges) &&
            all(w -> w isa VoronoiFVM.BoundaryEdgeAssemblyWorkspace, work.bedges)
        # All factory APIs are constructors, including the boundary-edge type.
        direct = (
            VoronoiFVM.NodeAssemblyWorkspace(sys, Float64, state.data, 1),
            VoronoiFVM.BoundaryNodeAssemblyWorkspace(sys, Float64, state.data, 1),
            VoronoiFVM.EdgeAssemblyWorkspace(sys, Float64, state.data, 1),
            VoronoiFVM.BoundaryEdgeAssemblyWorkspace(sys, Float64, state.data, 1),
        )
        prepared = (first(work.nodes), first(work.bnodes), first(work.edges), first(work.bedges))
        geometries = (:node, :bnode, :edge, :bedge)
        buffers = (:UK, :UK, :UKL, :UKL)
        for (created, cached, geometry, buffer) in zip(direct, prepared, geometries, buffers)
            contracts_ok &= typeof(created) === typeof(cached)
            contracts_ok &= getproperty(created, geometry).partition == 1
            contracts_ok &= getproperty(created, buffer) !== getproperty(cached, buffer)
        end
        contracts_ok &= length(work.nodes) == VoronoiFVM.num_partitions(sys.assembly_data)
        contracts_ok &= length(work.bnodes) == VoronoiFVM.num_partitions(sys.boundary_assembly_data)
        if partitioned
            contracts_ok &= length(work.nodes) > 1
        end
        @test contracts_ok

        isolation_ok = true
        for (collection, geometry, buffer, evaluator) in (
                (work.nodes, :node, :UK, :stor_evaluator),
                (work.edges, :edge, :UKL, :flux_evaluator),
                (work.bnodes, :bnode, :UK, :bstor_evaluator),
                (work.bedges, :bedge, :UKL, :bflux_evaluator),
            )
            for i in eachindex(collection), j in 1:(i - 1)
                isolation_ok &= getproperty(collection[i], geometry) !== getproperty(collection[j], geometry)
                isolation_ok &= getproperty(collection[i], buffer) !== getproperty(collection[j], buffer)
                first_eval = getproperty(collection[i], evaluator)
                second_eval = getproperty(collection[j], evaluator)
                isolation_ok &= first_eval.fwrap !== second_eval.fwrap
                isolation_ok &= first_eval.config !== second_eval.config
            end
        end
        @test isolation_ok

        # Compare independently with finite differences, including derivatives
        # crossing chunk boundaries and old-storage parameter contributions.
        h = 1.0e-6
        finite_jac = similar(actual.matrix)
        values = VoronoiFVM.dofs(u)
        for j in eachindex(values)
            saved = values[j]
            values[j] = saved + h
            plus = f01_assemble!(state, u, uold).residual
            values[j] = saved - h
            minus = f01_assemble!(state, u, uold).residual
            values[j] = saved
            finite_jac[:, j] .= (plus - minus) / (2 * h)
        end
        @test isapprox(actual.matrix, finite_jac; rtol = 1.0e-8, atol = 1.0e-7)
        finite_params = similar(actual.dudp)
        for j in eachindex(state.params)
            saved = state.params[j]
            state.params[j] = saved + h
            plus = f01_assemble!(state, u, uold).residual
            state.params[j] = saved - h
            minus = f01_assemble!(state, u, uold).residual
            state.params[j] = saved
            finite_params[:, j] .= (plus - minus) / (2 * h)
        end
        @test isapprox(actual.dudp, finite_params; rtol = 1.0e-8, atol = 1.0e-7)

        # Value changes reuse preparations, but must refresh both input tails
        # and geometry and clear outputs no longer written by a callback.
        state.params .= [4.0, 5.0]
        state.data[] = 2.0
        u[1, 1] = 1.25
        _, refreshed_ok = f01_check_fresh(state, u, uold; t = 2.0, embed = 3.0)
        reuse_ok = refreshed_ok && state.assembly_workspaces === work
        invalidate_state!(state)
        reuse_ok &= VoronoiFVM.assembly_workspaces!(state) === work
        @test reuse_ok

        # Legacy boundary scaling must not survive after legacy BCs are removed.
        boundary_robin!(sys; species = 1, region = 1, factor = 0.5, value = 1.0)
        _, robin_ok = f01_check_fresh(state, u, uold)
        sys.boundary_factors .= 0
        sys.boundary_values .= 0
        for bwork in work.bnodes
            bwork.bnode.dirichlet_value .= 7.0
        end
        _, cleared_ok = f01_check_fresh(state, u, uold)
        @test robin_ok && cleared_ok &&
            all(w -> all(iszero, w.bnode.dirichlet_value), work.bnodes) &&
            all(w -> w.bnode.Dirichlet == VoronoiFVM.Dirichlet(eltype(w.bnode.dirichlet_value)), work.bnodes) &&
            state.assembly_workspaces === work

        # Clone preparations lazily and privately, even when matrix patterns
        # are shared. Concurrent independent states use different data.
        clone = similar(state)
        clone_ok = isnothing(clone.assembly_workspaces)
        clonework = VoronoiFVM.assembly_workspaces!(clone)
        clone_ok &= clonework.nodes[1].UK !== work.nodes[1].UK
        clone_ok &= clonework.nodes[1].node !== work.nodes[1].node
        clone_ok &= clonework.nodes[1].src_evaluator.fwrap !== source_wrapper
        clone_ok &= clonework.nodes[1].rea_evaluator.fwrap !== reaction_wrapper
        clone_ok &= clonework.edges[1].flux_evaluator.config !== work.edges[1].flux_evaluator.config
        clone_ok &= clonework.bnodes[1].brea_evaluator.y !== work.bnodes[1].brea_evaluator.y
        states = [VoronoiFVM.SystemState(sys; data = Ref(d), params = copy(state.params)) for d in (3.0, 7.0)]
        private_workspaces = [VoronoiFVM.assembly_workspaces!(s) for s in states]
        for data_values in ((3.0, 7.0), (4.0, 9.0))
            for (s, d) in zip(states, data_values)
                s.data = Ref(d)
            end
            tasks = [Threads.@spawn f01_assemble!(s, u, uold) for s in states]
            results = fetch.(tasks)
            for (s, result, private) in zip(states, results, private_workspaces)
                fresh, fresh_ok = f01_check_fresh(s, u, uold)
                clone_ok &= fresh_ok &&
                    result.residual ≈ fresh.residual &&
                    result.matrix ≈ fresh.matrix &&
                    result.dudp ≈ fresh.dudp &&
                    s.assembly_workspaces === private
            end
        end
        @test clone_ok

        # Replacement data and explicit assembly data must reach every callback
        # without replacing workspaces or their AD preparations.
        before = f01_assemble!(state, u, uold)
        state.data = Ref(4.0)
        replaced, replaced_ok = f01_check_fresh(state, u, uold)
        data_ok = replaced_ok &&
            !(before.residual ≈ replaced.residual) &&
            state.assembly_workspaces === work &&
            src_evaluator.fwrap === source_wrapper &&
            rea_evaluator.fwrap === reaction_wrapper &&
            source_wrapper.data === state.data &&
            reaction_wrapper.data === state.data &&
            rea_evaluator.config === reaction_config
        explicit_data = Ref(6.0)
        explicit, explicit_ok = f01_check_fresh(state, u, uold; data = explicit_data)
        data_ok &= explicit_ok &&
            !(explicit.residual ≈ replaced.residual) &&
            state.data[] == 4.0 &&
            source_wrapper.data === explicit_data &&
            reaction_wrapper.data === explicit_data &&
            state.assembly_workspaces === work
        _, restored_ok = f01_check_fresh(state, u, uold)
        data_ok &= restored_ok &&
            state.assembly_workspaces === work &&
            source_wrapper.data === state.data &&
            reaction_wrapper.data === state.data
        @test data_ok
    end

    # Immutable data replaced through solve! must also refresh existing wrappers.
    sys = VoronoiFVM.System(
        [0.0, 1.0]; species = [1], data = 1.0,
        reaction = (f, u, node, data) -> (f[1] = u[1] - data)
    )
    state = VoronoiFVM.SystemState(sys)
    initial_solution = solve!(state; inival = 0.0, verbose = "")
    work = state.assembly_workspaces
    (; fwrap, config) = first(work.nodes).rea_evaluator
    initial_ok = all(≈(1.0), initial_solution) &&
        fieldtype(typeof(fwrap), :data) === Float64 &&
        fwrap.data === 1.0
    replaced_solution = solve!(state; data = 2.0, inival = 0.0, verbose = "")
    @test initial_ok &&
        all(≈(2.0), replaced_solution) &&
        state.assembly_workspaces === work &&
        first(work.nodes).rea_evaluator.fwrap === fwrap &&
        first(work.nodes).rea_evaluator.config === config &&
        fwrap.data === 2.0

    # Absent callbacks have neither AD configurations nor dense zero Jacobians.
    # Warmed preparation lookup must be substantially cheaper than rebuilding.
    sys = VoronoiFVM.System([0.0, 1.0]; species = [1, 64], unknown_storage = :sparse)
    state = VoronoiFVM.SystemState(sys)
    work = VoronoiFVM.assembly_workspaces!(state)
    absent_ok = work.nodes[1].oldstor_evaluator isa VoronoiFVM.ResEvaluator &&
        isnothing(work.nodes[1].rea_evaluator.config) &&
        isnothing(work.edges[1].flux_evaluator.config) &&
        VoronoiFVM.jac(work.nodes[1].rea_evaluator) isa VoronoiFVM.Zeros &&
        all(iszero, VoronoiFVM.res(work.nodes[1].rea_evaluator)) &&
        all(iszero, VoronoiFVM.jac(work.nodes[1].rea_evaluator))
    VoronoiFVM.AssemblyWorkspaces(sys, Float64, state.data)
    cached_bytes = minimum([@allocated VoronoiFVM.assembly_workspaces!(state) for _ in 1:3])
    fresh_bytes = minimum([@allocated VoronoiFVM.AssemblyWorkspaces(sys, Float64, state.data) for _ in 1:3])
    @test absent_ok && 10 * cached_bytes < fresh_bytes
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
    @testset "C04: target-interval step clipping" begin
        test_c04()
    end
    @testset "C05: accepted timestamps and sampling" begin
        test_c05()
    end
    @testset "C06: accepted partial solutions after failure" begin
        test_c06()
    end
    @testset "C16: initialization context and initial snapshots" begin
        test_c16()
    end
    @testset "C07: impedance storage linearization" begin
        test_c07()
    end
    @testset "C08: nonsymmetric impedance storage" begin
        test_c08()
    end
    @testset "C09: linear-solver return codes" begin
        test_c09()
    end
    @testset "C10: SciML callback forwarding" begin
        test_c10()
    end
    @testset "C11: state-specific SciML data" begin
        test_c11()
    end
    @testset "C12: SciML cache invalidation" begin
        test_c12()
    end
    @testset "C13: physics keyword aliases and diagnostics" begin
        test_c13()
    end
    @testset "Generic operator callback reset" begin
        test_generic_operator_reset()
    end
    @testset "F01: state-private assembly preparations" begin
        test_f01()
    end
    return true
end

end
