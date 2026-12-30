"""
$(TYPEDEF)

Abstract supertype for all statistic measures.
"""
abstract type AbstractStatistic end
statistic_symbol(s::AbstractStatistic) = Base.typename(typeof(s)).name
reduced_statistic_symbol(s::AbstractStatistic) = statistic_symbol(s) * "_reduced"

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

export ChiSquared, Cash, measure
