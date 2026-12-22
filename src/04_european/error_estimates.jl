import FinancialMonteCarlo: variance, confinter

"""
    variance(mcProcess, underlying, rfCurve, method, payoff)

Variance per path of the discounted price of `payoff` (one per strike for a smile) with a `Vibrato`, `VibratoSaltando`,
`VibratoMonteCarlo.Conditional` or `VibratoMonteCarlo.ConditionalSaltando` method: the variance of the price estimate is
this value divided by `Nsim`, as for the `MonteCarloConfiguration` of FinancialMonteCarlo. The sample of a path is its
price given what the method conditions on:
- with `VibratoMonteCarloStandard` and `VibratoMonteCarlo.VibratoMonteCarloStratified` it includes the noise of the inner draws;
- the error of a quadrature is a bias, and is not in it;
- with `FinancialMonteCarlo.AntitheticMC` it is computed on the averages of the antithetic pairs;
- with `FinancialMonteCarlo.SobolMC` the points are not independent, and it is not an error estimate.

It throws an `ArgumentError` for `PureLRM`, which simulates no paths, for American options, and for inputs that carry
derivatives: it estimates the error of the price, not of its derivatives.
"""
variance(mcProcess::FinancialMonteCarlo.BaseProcess, und::FinancialMonteCarlo.AbstractUnderlying, rfCurve::FinancialMonteCarlo.AbstractZeroRateCurve, method::AbstractVibratoMethod, payoff::Union{FinancialMonteCarlo.AbstractPayoff, FinancialMonteCarlo.AbstractSmile}) = price_and_variance(mcProcess, und, rfCurve, method, payoff)[2]

"""
    confinter(mcProcess, underlying, rfCurve, method, payoff, alpha = 99 // 100)

Confidence interval `(lower, upper)` at level `alpha` for the price of `payoff` (one per strike for a smile), from
[`variance`](@ref) and the Student t quantile of the number of independent samples, with the same methods, errors and
limits.
"""
function confinter(mcProcess::FinancialMonteCarlo.BaseProcess, und::FinancialMonteCarlo.AbstractUnderlying, rfCurve::FinancialMonteCarlo.AbstractZeroRateCurve, method::AbstractVibratoMethod, payoff::Union{FinancialMonteCarlo.AbstractPayoff, FinancialMonteCarlo.AbstractSmile}, alpha::Real = 99 // 100)
    prices, variances = price_and_variance(mcProcess, und, rfCurve, method, payoff)
    return FinancialMonteCarlo.student_intervals(prices, variances, method.mc.Nsim, alpha, FinancialMonteCarlo.sample_count(method.mc))
end

# The estimators are FinancialMonteCarlo's (antithetic pairs, smiles, Float32), on the values of the paths. No weight: it is
# not `true` only when κ or T carry derivatives, which are refused.
function price_and_variance(mcProcess, und, rfCurve, method::PathMethod, eu_opt::EuropeanLike)
    prices, squares = FinancialMonteCarlo.path_moments(reduce_paths(discounted_samples, mcProcess, und, rfCurve, method, eu_opt), method.mc)
    check_argument(!carries_derivatives(sum(prices)), "variance and confinter estimate the error of a price, not of its derivatives: they take inputs without derivatives.")
    return host_values(prices), host_values(FinancialMonteCarlo.per_path_variance(squares, method.mc))
end
# On the host, as the prices of pricer: the moments of a smile stay on the device in CudaMode.
host_values(x::Number) = x
host_values(x::AbstractArray) = to_host(x)
price_and_variance(mcProcess, und, rfCurve, method::PathMethod, payoff) = throw(ArgumentError("variance and confinter of $(nameof(typeof(method))) support European payoffs and smiles, not $(nameof(typeof(payoff)))."))
price_and_variance(mcProcess, und, rfCurve, ::PureLRM, payoff) = throw(ArgumentError("PureLRM simulates no paths, so it has no variance per path: use Vibrato or VibratoSaltando for a confidence interval."))

# One row per path: a smile on the host is a vector of vectors.
discounted_samples(values, weight, discount = true) = sample_rows(values) .* discount
sample_rows(values) = values
sample_rows(values::AbstractVector{<:AbstractVector}) = stack(values; dims = 1)
