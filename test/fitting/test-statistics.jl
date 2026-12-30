using Test
using SpectralFitting
using OptimizationOptimJL

import SpectralFitting.ForwardDiff

@testset "cash" begin
    S = [3.0, 0.0, 7.0]
    ŷ = [2.0, 1.5, 8.0]

    # a bin with no counts contributes 2ŷ
    @test measure(Cash(), [0.0], [1.5], nothing) == 3.0
    @test measure(Cash(), S, ŷ, nothing) ≈
        2 * ((2 - 3 + 3 * log(3 / 2)) + 1.5 + (8 - 7 + 7 * log(7 / 8)))

    # best possible value is zero
    @test measure(Cash(), S, S, nothing) == 0

    # observing counts where none are predicted is impossible
    @test measure(Cash(), [1.0], [0.0], nothing) == Inf
    @test measure(Cash(), [1.0], [-1.0], nothing) == Inf

    # derivative is 2 * (1 - S / ŷ), including where there are no counts
    grad = ForwardDiff.gradient(y -> measure(Cash(), S, y, nothing), ŷ)
    @test grad ≈ @. 2 * (1 - S / ŷ)
end

@testset "cash-fit" begin
    # sparse counts, with plenty of empty bins
    energy = collect(range(1.0, 10.0, 41))
    counts = zeros(40)
    counts[1:12] .= [9, 5, 6, 3, 0, 2, 1, 0, 1, 0, 0, 1]
    data = make_dummy_dataset(counts, energy)

    model = PowerLaw(K = FitParam(5.0), a = FitParam(2.0))
    result = fit(FittingProblem(model => data), BFGS(); stat = Cash())

    @test isfinite(result.stats[1])
    # when the normalisation is free, the maximum likelihood solution must
    # predict the same total number of counts as were observed
    @test sum(calculate_objective!(result, result.u)[1]) ≈ sum(counts) rtol = 1.0e-4
    @test result.stats[1] ≈ measure(Cash(), result)
end
