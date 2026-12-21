module benchmark_f01

using VoronoiFVM
using LinearAlgebra: I, kron
using SparseArrays: sparse, spdiagm
using Statistics: median

# Run explicitly, not as part of basictests:
# include("test/benchmark_f01.jl"); benchmark_f01.main()
function verify(state, coordinates, species, unknown_storage)
    weights = 1.0 ./ diff(coordinates)
    diagonal = [weights; 0.0] + [0.0; weights]
    laplace = spdiagm(-1 => -weights, 0 => diagonal, 1 => -weights)
    active = unknown_storage == :sparse ? ones(length(species)) : zeros(maximum(species))
    if unknown_storage == :dense
        active[species] .= 1.0
    end
    expected = kron(laplace, spdiagm(0 => active))
    if unknown_storage == :dense
        expected += kron(sparse(I, length(coordinates), length(coordinates)), spdiagm(0 => 1.0 .- active))
    end
    @assert all(iszero, VoronoiFVM.dofs(state.residual))
    @assert isapprox(sparse(state.matrix), expected; rtol = 1.0e-12, atol = 1.0e-12)
    return nothing
end

function first_assembly(sys, u)
    # State construction is excluded; measure the first assembly's local
    # preparation and sparse-pattern growth after compilation has warmed up.
    state = VoronoiFVM.SystemState(sys)
    return @timed VoronoiFVM.evaluate_residual_and_jacobian!(state, u)
end

function probe(species; nodes = 101, samples = 30, unknown_storage = :sparse, assembly = :edgewise)
    function flux!(f, u, edge, data)
        for i in eachindex(f)
            f[i] = u[i, 1] - u[i, 2]
        end
        return nothing
    end
    coordinates = collect(range(0.0, 1.0; length = nodes))
    sys = VoronoiFVM.System(
        coordinates; species, flux = flux!,
        unknown_storage, assembly
    )
    state = VoronoiFVM.SystemState(sys)
    u = unknowns(sys; inival = 1.0)
    assemble!() = VoronoiFVM.evaluate_residual_and_jacobian!(state, u)
    assemble!()
    assemble!()
    first_assembly(sys, u)
    GC.gc()
    measurements = [@timed assemble!() for _ in 1:samples]
    first_measurements = [first_assembly(sys, u) for _ in 1:samples]
    verify(state, coordinates, species, unknown_storage)
    return (;
        species, nodes, unknown_storage, assembly, samples, dofs = num_dof(sys),
        first_seconds = minimum(m.time for m in first_measurements),
        first_median_seconds = median(m.time for m in first_measurements),
        first_bytes = minimum(m.bytes for m in first_measurements),
        seconds = minimum(m.time for m in measurements),
        median_seconds = median(m.time for m in measurements),
        bytes = minimum(m.bytes for m in measurements),
        verified = true,
    )
end

function cases()
    return [
        (; nodes, unknown_storage, species)
            for nodes in (101, 1001)
            for (unknown_storage, species) in ((:dense, [1, 2]), (:sparse, [1, 2]), (:sparse, [1, 64]))
    ]
end

function main(; samples = 30)
    return [probe(case.species; nodes = case.nodes, unknown_storage = case.unknown_storage, samples) for case in cases()]
end

function measure_local!(e, UKL, config; samples)
    V = VoronoiFVM
    evaluate!() = V.ForwardDiff.jacobian!(e.result, e.fwrap, e.y, UKL, config)
    evaluate!()
    evaluate!()
    measurements = [@timed evaluate!() for _ in 1:samples]
    return (;
        seconds = minimum(m.time for m in measurements),
        bytes = minimum(m.bytes for m in measurements),
    )
end

# Isolate chunk policy from sparse indexing and workspace construction.
# Compare full-width AD with bounded chunks at the same callback-array layout.
function chunks(; nspec = 64, samples = 20)
    V = VoronoiFVM
    function scalar_flux!(f, u, edge, data)
        for i in eachindex(f)
            f[i] = u[i, 1]^2 - u[i, 2]^2
        end
        return nothing
    end
    sys = V.System([0.0, 1.0]; species = [1, nspec], flux = scalar_flux!, unknown_storage = :sparse)
    V._complete!(sys)
    edge = V.Edge(sys)
    UKL = ones(2 * nspec)
    evaluator = V.ResJacEvaluator(sys.physics, nothing, :flux, UKL, edge, nspec)
    return [
        (;
                width,
                measure_local!(
                    evaluator, UKL,
                    V.ForwardDiff.JacobianConfig(
                        evaluator.fwrap, evaluator.y, UKL, V.ForwardDiff.Chunk(UKL, width)
                    ); samples
                )...,
            ) for width in unique([length(UKL), 4, 8, 12, 16])
    ]
end

end
