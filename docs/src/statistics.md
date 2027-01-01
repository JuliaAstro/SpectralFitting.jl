# Choosing a fit statistic

The statistic used in a fit is chosen with the `stat` keyword argument of `fit`:

```julia
using SpectralFitting, OptimizationOptimJL

result = fit(prob, BFGS(); stat = WStat())
```

Which statistic to use depends on how the uncertainties in the data and in the background are distributed:

| Data     | Background                       | Statistic              |
|:---------|:---------------------------------|:-----------------------|
| Gaussian | None, or Gaussian and subtracted | [`ChiSquared`](@ref)   |
| Poisson  | None                             | [`Cash`](@ref)         |
| Poisson  | Poisson                          | [`WStat`](@ref)        |
| Poisson  | Gaussian                         | [`PGStat`](@ref)       |

Photon counting data is Poisson distributed. [`ChiSquared`](@ref) is an approximation when there are many counts in each bin, but can give biased parameters even when the number of counts is large ([Humphrey et al. 2009](https://arxiv.org/abs/0811.2796)).

!!! note
    The `LevenbergMarquadt` algorithm is a least squares method, and can only be used with [`ChiSquared`](@ref). All other statistics need an algorithm from [Optimization.jl](https://docs.sciml.ai/Optimization/stable/), such as those in OptimizationOptimJL.jl.

## Including the background

The difference of two Poisson variables is not itself Poisson distributed, so the background must not be subtracted when using any of the Poisson statistics. [`WStat`](@ref) and [`PGStat`](@ref) instead use the background of the dataset directly, accounting for differences in the exposure time and the extraction area. There is no need to call `subtract_background!`, and doing so will result in an error.

The model that is fitted describes only the source. The background in each bin is replaced by its most likely value given the model and the data, and so does not add any parameters to the fit.

!!! warning
    [`WStat`](@ref) is known to be biased for weak sources when many bins have few or no background counts. Consider grouping the data such that each bin has at least a few background counts.

These statistics are defined in the same way as in [XSPEC](https://heasarc.gsfc.nasa.gov/xanadu/xspec/manual/XSappendixStatistics.html). Note that XSPEC will use the W-statistic for `cstat` whenever there is a background, whereas here it must be selected explicitly.
