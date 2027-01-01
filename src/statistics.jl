"""
$(TYPEDEF)

Abstract supertype for all statistic measures.
"""
abstract type AbstractStatistic end
statistic_symbol(s::AbstractStatistic) = Base.typename(typeof(s)).name
reduced_statistic_symbol(s::AbstractStatistic) = statistic_symbol(s) * "_reduced"

"""
    ChiSquared()

The ``\\chi^2`` statistic, for data with Gaussian uncertainties.
"""
struct ChiSquared <: AbstractStatistic end

statistic_symbol(::ChiSquared) = "χ²"
reduced_statistic_symbol(::ChiSquared) = "χᵥ²"

measure(::ChiSquared, y, ŷ, σ²) = sum(@.((y - ŷ)^2 / σ²))

"""
    Cash()

The C-statistic for Poisson distributed data with no background (Cash 1979),
normalised such that it tends to ``\\chi^2`` in the limit of many counts:

```math
C = 2 \\sum_i \\hat{y}_i - S_i + S_i \\left( \\ln S_i - \\ln \\hat{y}_i \\right)
```

where ``S_i`` are the observed counts and ``\\hat{y}_i`` the counts predicted by
the model. Bins with no observed counts contribute ``2 \\hat{y}_i``.
"""
struct Cash <: AbstractStatistic end

statistic_symbol(::Cash) = "C-stat"

# S * log(S / μ), using the limit of 0 when there are no counts
_xlogratio(S, μ) = iszero(S) ? zero(S * μ) : S * (log(S) - log(μ))

function measure(::Cash, S, ŷ, _) # ignores variance
    # avoid errors in log
    any(<(0), ŷ) && return Inf
    any(<(0), S) && return Inf
    return 2 * sum(@.(ŷ - S + _xlogratio(S, ŷ)))
end

"""
    abstract type AbstractBackgroundStatistic <: AbstractStatistic

Statistics that use the observed background spectrum directly, instead of it
being subtracted from the data. Datasets used with these statistics must have a
background, and must not have had it subtracted.

In all of these, the background in each bin is a nuisance parameter that is
replaced by its maximum likelihood value for the given model, such that there are
no additional parameters to fit.
"""
abstract type AbstractBackgroundStatistic <: AbstractStatistic end

Base.broadcastable(s::AbstractBackgroundStatistic) = Ref(s)

"""
    WStat()

The W-statistic, for Poisson distributed data with a Poisson distributed
background (Wachter et al. 1979). This is what XSPEC uses for `cstat` when a
background spectrum has been loaded.

```math
W = 2 \\sum_i
    \\mu_i - S_i + S_i \\ln \\frac{S_i}{\\mu_i}
    + b_i - B_i + B_i \\ln \\frac{B_i}{b_i},
\\qquad \\mu_i = \\hat{y}_i + \\alpha b_i
```

where ``S_i`` and ``B_i`` are the observed source and background counts,
``\\hat{y}_i`` are the source counts predicted by the model, ``b_i`` is the
maximum likelihood background, and ``\\alpha`` scales the background observation
to the source observation.

!!! warning
    The W-statistic is known to be biased when many bins have few or no
    background counts. Consider grouping the data such that each bin has at
    least a few background counts.

See also [`Cash`](@ref) and [`PGStat`](@ref).
"""
struct WStat <: AbstractBackgroundStatistic end

statistic_symbol(::WStat) = "W-stat"

# maximum likelihood estimate of the background counts, being the positive root of
#   α(1 + α)b² + ((1 + α)ŷ - α(S + B))b - Bŷ = 0
# written to avoid cancellation, and to be differentiable when B = 0
function _profile_background(::WStat, S, ŷ, B, α)
    a = α * (1 + α)
    c = (1 + α) * ŷ - α * (S + B)
    iszero(B) && return max(zero(c), -c / a)
    d = sqrt(c^2 + 4 * a * B * ŷ)
    return c > 0 ? 2 * B * ŷ / (c + d) : (d - c) / (2 * a)
end

_predicted_counts(s::WStat, S, ŷ, B, α) = ŷ + α * _profile_background(s, S, ŷ, B, α)

function _wstat_bin(S, ŷ, B, α)
    b = _profile_background(WStat(), S, ŷ, B, α)
    μ = ŷ + α * b
    return μ - S + _xlogratio(S, μ) + b - B + _xlogratio(B, b)
end

"""
    measure(::WStat, S, ŷ, B, α)

Measure the [`WStat`](@ref) for source counts `S`, model predicted source counts
`ŷ`, background counts `B`, and background scaling `α`.
"""
function measure(s::WStat, S, ŷ, B, α)
    # avoid errors in log
    any(<(0), ŷ) && return Inf
    (any(<(0), S) || any(<(0), B)) && return Inf
    return 2 * sum(_wstat_bin.(S, ŷ, B, α))
end

"""
    PGStat()

The profile Gaussian statistic, for Poisson distributed data with a background
that has Gaussian uncertainties. This is appropriate when the background is not
itself a counting measurement, for example, when it has been estimated by a
model.

```math
PG = 2 \\sum_i
    \\mu_i - S_i + S_i \\ln \\frac{S_i}{\\mu_i}
    + \\frac{(B_i - b_i)^2}{2 \\sigma_i^2},
\\qquad \\mu_i = \\hat{y}_i + \\alpha b_i
```

where ``\\sigma_i`` is the uncertainty on the background ``B_i``, and all other
symbols are as in [`WStat`](@ref).

The maximum likelihood background ``b_i`` is permitted to be negative, as in
XSPEC, but the total predicted counts ``\\mu_i`` are not.
"""
struct PGStat <: AbstractBackgroundStatistic end

statistic_symbol(::PGStat) = "PG-stat"

# maximum likelihood estimate of the total (source and background) counts, being
# the positive root of
#   μ² - (ŷ + β - s²)μ - S s² = 0
# where β = αB and s = ασ are the background and its uncertainty, scaled to the
# source observation
function _profile_total(::PGStat, S, ŷ, β, s²)
    p = ŷ + β - s²
    (iszero(S) || iszero(s²)) && return max(zero(p), p)
    d = sqrt(p^2 + 4 * S * s²)
    return p < 0 ? 2 * S * s² / (d - p) : (p + d) / 2
end

_predicted_counts(s::PGStat, S, ŷ, B, σ², α) = _profile_total(s, S, ŷ, α * B, α^2 * σ²)

function _pgstat_bin(S, ŷ, B, σ², α)
    β, s² = α * B, α^2 * σ²
    μ = _profile_total(PGStat(), S, ŷ, β, s²)
    # without any uncertainty the background is known exactly
    penalty = iszero(s²) ? zero(μ) : (ŷ + β - μ)^2 / (2 * s²)
    return μ - S + _xlogratio(S, μ) + penalty
end

"""
    measure(::PGStat, S, ŷ, B, σ², α)

Measure the [`PGStat`](@ref) for source counts `S`, model predicted source counts
`ŷ`, background counts `B` with variance `σ²`, and background scaling `α`.
"""
function measure(::PGStat, S, ŷ, B, σ², α)
    # avoid errors in log
    any(<(0), ŷ) && return Inf
    any(<(0), S) && return Inf
    return 2 * sum(_pgstat_bin.(S, ŷ, B, σ², α))
end

export ChiSquared, Cash, WStat, PGStat, measure
