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

# The W-statistic as it is written in the XSPEC manual (Appendix B), including
# all of the special cases. Here `m` is a rate, and `ts` and `tb` the (scaled)
# exposure times.
function xspec_wstat(S, m, B, ts, tb)
    W = if S == 0
        ts * m - B * log(tb / (ts + tb))
    elseif B == 0
        if m < S / (ts + tb)
            -tb * m - S * log(ts / (ts + tb))
        else
            ts * m + S * (log(S) - log(ts * m) - 1)
        end
    else
        c = (ts + tb) * m - S - B
        d = sqrt(c^2 + 4 * (ts + tb) * B * m)
        f = c >= 0 ? 2 * B * m / (c + d) : (d - c) / (2 * (ts + tb))
        ts * m + (ts + tb) * f - S * log(ts * m + ts * f) - B * log(tb * f) -
            S * (1 - log(S)) - B * (1 - log(B))
    end
    return 2W
end

@testset "wstat" begin
    ts, tb = 3.0, 7.5
    α = ts / tb
    for S in (0.0, 1.0, 4.0, 250.0), B in (0.0, 1.0, 12.0, 300.0), m in (0.01, 0.7, 5.0, 90.0)
        ŷ = ts * m
        w = measure(WStat(), [S], [ŷ], [B], α)
        @test w ≈ xspec_wstat(S, m, B, ts, tb) atol = 1.0e-9 rtol = 1.0e-9

        # is the profiled background really the most likely one?
        joint(b) = measure(Cash(), [S], [ŷ + α * b], nothing) + measure(Cash(), [B], [b], nothing)
        @test w <= minimum(joint, range(0.0, 2 * (S + B) + 1, 10_001)) + 1.0e-9
        b = SpectralFitting._profile_background(WStat(), S, ŷ, B, α)
        @test b >= 0
        @test w ≈ joint(b) atol = 1.0e-9

        # by the envelope theorem, the derivative is that at fixed background
        dw = ForwardDiff.derivative(y -> measure(WStat(), [S], [y], [B], α), ŷ)
        @test dw ≈ 2 * (1 - S / (ŷ + α * b)) atol = 1.0e-7
    end

    # sums over bins
    S, ŷ, B = [0.0, 3.0, 9.0], [0.5, 2.0, 4.0], [2.0, 0.0, 6.0]
    @test measure(WStat(), S, ŷ, B, α) ≈
        sum(measure(WStat(), S[i:i], ŷ[i:i], B[i:i], α) for i in 1:3)

    # no source is still a valid model
    @test isfinite(measure(WStat(), S, zeros(3), B, α))
    @test measure(WStat(), [0.0], [0.0], [0.0], α) == 0
    @test measure(WStat(), S, -ŷ, B, α) == Inf

    @test_throws DimensionMismatch measure(WStat(), S, ŷ, B[1:2], α)

    # a well known background is the same as Cash with that background added
    @test measure(WStat(), [9.0], [4.0], [6.0e8], 1.0e-8) ≈
        measure(Cash(), [9.0], [10.0], nothing) rtol = 1.0e-5
end

function make_background_dataset(source_counts, background_counts, energy; errors = nothing)
    # copy, else datasets made from the same counts would alias one another
    data = make_dummy_dataset(copy(source_counts), energy; exposure_time = 2.0)
    bkg = make_dummy_dataset(copy(background_counts), energy; exposure_time = 5.0).spectrum
    bkg.background_scale = 4.0
    bkg.errors = errors
    data.background = bkg
    return data
end

@testset "wstat-fit" begin
    # noiseless data, so that the input parameters should be recovered exactly
    energy = collect(range(1.0, 10.0, 41))
    truth = PowerLaw(K = FitParam(60.0), a = FitParam(1.5))
    src = 2.0 .* invokemodel(energy, truth)
    bkg = collect(range(80.0, 40.0, 40))
    # (2 / 5) for exposure and (1 / 4) for area
    α = 0.1

    data = make_background_dataset(src .+ α .* bkg, bkg, energy)
    @test background_scaling(data) ≈ α

    model = PowerLaw(K = FitParam(50.0), a = FitParam(2.0))
    prob = FittingProblem(model => data)
    @inferred SpectralFitting._unpack_config(prob; stat = WStat())

    for alg in (BFGS(), NelderMead())
        result = fit(prob, alg; stat = WStat())
        @test result.u ≈ [60.0, 1.5] rtol = 1.0e-3
        @test result.stats[1] ≈ 0 atol = 1.0e-4
        @test measure(WStat(), result) ≈ result.stats[1]
        # residuals must account for the background too
        @test SpectralFitting.residuals(result[1]) ≈ zeros(40) atol = 1.0e-1
    end

    # datasets that are normalised or masked should give the same answer
    normed = make_background_dataset(src .+ α .* bkg, bkg, energy; errors = sqrt.(bkg))
    set_units!(normed, u"counts / (s * keV)")
    mask_energies!(normed, 2.0, 8.0)
    result = fit(FittingProblem(model => normed), BFGS(); stat = WStat())
    @test result.u ≈ [60.0, 1.5] rtol = 1.0e-3

    # multiple datasets
    result = fit(FittingProblem(model => data, model => normed), BFGS(); stat = WStat())
    @test result[1].u ≈ [60.0, 1.5] rtol = 1.0e-3
    @test result[2].u ≈ [60.0, 1.5] rtol = 1.0e-3

    # must have a background to use
    @test_throws "no background" fit(
        FittingProblem(model => make_dummy_dataset(src, energy)), BFGS(); stat = WStat(),
    )
    result = fit(prob, BFGS(); stat = Cash())
    @test_throws "No background in the fit" measure(WStat(), result)
end

# as written in the XSPEC manual (Appendix B)
function xspec_pgstat(S, m, B, σ, ts, tb)
    if S == 0
        return 2 * (ts * m + B * (ts / tb) - σ^2 * (ts / tb)^2 / 2)
    end
    c = ts * σ^2 - tb * B + tb^2 * m
    d = sqrt(c^2 - 4 * tb^2 * (ts * σ^2 * m - S * σ^2 - tb * B * m))
    f = (d - c) / (2 * tb^2)
    return 2 * (
        ts * (m + f) - S * log(ts * m + ts * f) + (B - tb * f)^2 / (2 * σ^2) -
            S * (1 - log(S))
    )
end

@testset "pgstat" begin
    ts, tb = 3.0, 7.5
    α = ts / tb
    for S in (0.0, 1.0, 4.0, 250.0), B in (0.0, 1.0, 12.0, 300.0), σ in (0.5, 4.0, 20.0),
            m in (0.01, 0.7, 5.0, 90.0)

        ŷ = ts * m
        pg = measure(PGStat(), [S], [ŷ], [B], [σ^2], α)
        μ = SpectralFitting._profile_total(PGStat(), S, ŷ, α * B, (α * σ)^2)
        @test μ >= 0
        # for empty bins XSPEC allows the total predicted counts to be negative
        if S > 0 || μ > 0
            @test pg ≈ xspec_pgstat(S, m, B, σ, ts, tb) atol = 1.0e-7 rtol = 1.0e-7
        end

        # is the profiled background really the most likely one?
        joint(μ) = measure(Cash(), [S], [μ], nothing) + ((B - (μ - ŷ) / α) / σ)^2
        @test pg <= minimum(joint, range(0.0, 2 * (S + ŷ + α * B) + 1, 10_001)) + 1.0e-9
        @test pg ≈ joint(μ) atol = 1.0e-9

        # derivative at fixed background, except on the μ = 0 boundary
        if μ > 0
            dpg = ForwardDiff.derivative(y -> measure(PGStat(), [S], [y], [B], [σ^2], α), ŷ)
            @test dpg ≈ 2 * (1 - S / μ) atol = 1.0e-6
        end
    end

    S, ŷ, B, σ² = [0.0, 3.0, 9.0], [0.5, 2.0, 4.0], [2.0, 0.0, 6.0], [2.0, 1.0, 6.0]
    @test isfinite(measure(PGStat(), S, zeros(3), B, σ², α))
    @test measure(PGStat(), S, -ŷ, B, σ², α) == Inf
    @test_throws DimensionMismatch measure(PGStat(), S, ŷ, B[1:2], σ²[1:2], α)

    # with no uncertainty, the same as Cash with the background added
    @test measure(PGStat(), S, ŷ, B, zeros(3), α) ≈ measure(Cash(), S, ŷ .+ α .* B, nothing)

    # when there are many counts, tends to W-stat
    @test measure(PGStat(), [1.0e6], [8.0e5], [5.0e5], [5.0e5], α) ≈
        measure(WStat(), [1.0e6], [8.0e5], [5.0e5], α) rtol = 1.0e-2
end

@testset "pgstat-fit" begin
    energy = collect(range(1.0, 10.0, 41))
    truth = PowerLaw(K = FitParam(60.0), a = FitParam(1.5))
    src = 2.0 .* invokemodel(energy, truth)
    bkg = collect(range(80.0, 40.0, 40))
    errors = collect(range(4.0, 6.0, 40))

    data = make_background_dataset(src .+ 0.1 .* bkg, bkg, energy; errors = errors)
    model = PowerLaw(K = FitParam(50.0), a = FitParam(2.0))
    prob = FittingProblem(model => data)
    @inferred SpectralFitting._unpack_config(prob; stat = PGStat())

    result = fit(prob, BFGS(); stat = PGStat())
    @test result.u ≈ [60.0, 1.5] rtol = 1.0e-3
    @test measure(PGStat(), result) ≈ result.stats[1]
    @test SpectralFitting.residuals(result[1]) ≈ zeros(40) atol = 1.0e-1

    # the variance must be the same irrespective of the units of the dataset
    normed = make_background_dataset(src .+ 0.1 .* bkg, bkg, energy; errors = copy(errors))
    set_units!(normed, u"counts / (s * keV)")
    layout = SpectralFitting.ContiguouslyBinned(preferred_units(normed, PGStat()))
    @test make_background(layout, normed) ≈ bkg
    @test make_background_variance(layout, normed) ≈ errors .^ 2
    result = fit(FittingProblem(model => normed), BFGS(); stat = PGStat())
    @test result.u ≈ [60.0, 1.5] rtol = 1.0e-3

    # must have errors on the background
    no_errors = make_background_dataset(src .+ 0.1 .* bkg, bkg, energy)
    @test_throws "no errors" fit(FittingProblem(model => no_errors), BFGS(); stat = PGStat())
end
