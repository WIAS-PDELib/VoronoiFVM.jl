# Exercise the main System construction, assembly, and solve paths in one
# and two space dimensions. Keeping the workload small limits
# precompilation cost while still covering both assembly strategies and
# unknown storage types.
@compile_workload let
    n = 5
    X = 0:(1.0 / n):1
    grids = (simplexgrid(X), simplexgrid(X, X))

    flux!(y, u, edge, data) = y[1] = u[1, 1] - u[1, 2]

    reaction!(y, u, node, data) = y[1] = u[1, 1]^3 - 10

    function bc!(y, u, node, data)
        boundary_dirichlet!(y, u, node; region = 1, value = 0)
        boundary_dirichlet!(y, u, node; region = 2, value = 1)
    end

    for assembly in (:cellwise, :edgewise),
            unknown_storage in (:dense, :sparse),
            grid in grids

        sys = VoronoiFVM.System(
            grid; species = 1, flux = flux!, reaction = reaction!, breaction = bc!,
            assembly, unknown_storage
        )
        solve(sys; verbose = "")
    end

    sys = VoronoiFVM.System(
        grids[1]; species = 1, flux = flux!, reaction = reaction!, breaction = bc!,
        assembly = :cellwise, unknown_storage = :dense
    )
    control = SolverControl()
    fixed_timesteps!(control, 0.05)
    solve(sys; times = (0.0, 0.1), control, verbose = "")
end
