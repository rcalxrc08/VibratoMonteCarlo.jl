# Score-adapted stratification of the inner Gaussian (#103): the strata of |Z|, once per method, from closed forms.

"""
    VibratoMonteCarlo.VibratoMonteCarloStratified(Nsim_lrm = 32, alpha = 0.5, profile = (1, 1, 1, 1))

Experimental. Inner integration by stratified Monte Carlo: the half line of `|Z|` is cut in `cld(Nsim_lrm, 2)` strata and
every outer path draws one new sample in each, paired with its reflection, weighted by the probability of the stratum. The
estimate is unbiased for every payoff, with no need of its singular points. Gaussian inner laws only, on the host, with
any sampling of the `MonteCarloConfiguration`.

The strata have equal mass under the density `2φ(t) ((1 - alpha) + alpha g(t) / E[g(|Z|)])`, where
`g(t) = Σₖ profile[k] |Heₖ(t)| / √(k!)` follows the size of the scores of order `k`: `alpha = 0` gives strata of equal
probability, the best for values, `alpha = 1` the best for second and higher derivatives. The strata change only the variance.

For payoffs with known singular points (European and binary options) prefer `VibratoMonteCarloGaussLegendre`: this rule is
for the second derivatives of payoffs without a `singular_points` method, in place of `VibratoMonteCarloStandard`.
"""
struct VibratoMonteCarloStratified{P} <: AbstractVibrato
    Nsim_lrm::Int
    alpha::Float64
    profile::NTuple{P, Float64}
    # P(|Z| > b_j) at the bounds of the strata, from 1 (b_0 = 0) to 0 (b_M = ∞): values, the same for every price
    survival::Vector{Float64}
    function VibratoMonteCarloStratified(Nsim_lrm::Int = 32, alpha::Real = 0.5, profile::NTuple{P, Real} = (1, 1, 1, 1)) where {P}
        check_strata(Nsim_lrm, alpha, profile)
        weights = map(Float64, profile)
        return new{P}(Nsim_lrm, alpha, weights, strata_survival(cld(Nsim_lrm, 2), Float64(alpha), weights))
    end
end

function check_strata(Nsim_lrm, alpha, profile)
    check_positive(Nsim_lrm, "number of inner simulations of VibratoMonteCarloStratified")
    check_argument(0 <= alpha <= 1, "alpha of VibratoMonteCarloStratified must be in [0, 1], got $alpha")
    check_argument(1 <= length(profile) <= 20, "profile of VibratoMonteCarloStratified must have 1 to 20 weights, got $(length(profile))")
    return check_argument(all(w -> isfinite(w) && w >= 0, profile) && any(>(0), profile), "weights of the profile of VibratoMonteCarloStratified must be finite, nonnegative and not all zero, got $profile")
end

# The probabilists' Hermite polynomial He_n(t).
function hermite(n, t)
    previous, current = zero(t), one(t)
    for k = 1:n
        previous, current = current, @muladd t * current - (k - 1) * previous
    end
    return current
end
normal_density(t) = exp(log_density_default(t))
half_normal_survival(t) = 2 * normcdf(-t)
# The positive roots of He_n, decreasing: Gauss-Hermite nodes (weight exp(-x²)) times √2.
hermite_roots(n) = reverse!(filter!(>(sqrt(eps())), gausshermite(n)[1] .* sqrt2))
# ∫_t^∞ 2φ|He_n|, n ≥ 1: φ He_{n-1} is minus an antiderivative of φ He_n, whose sign changes at every root above t.
# Summed from the tail, so it keeps its relative accuracy there.
function hermite_tail(n, roots, t)
    antiderivative(x) = normal_density(x) * hermite(n - 1, x)
    total, upper, sign = zero(t), zero(t), 1
    for root in roots
        root <= t && break
        lower = antiderivative(root)
        total += sign * (lower - upper)
        upper, sign = lower, -sign
    end
    return 2 * (total + sign * (antiderivative(t) - upper))
end

# P(|Z| > b_j) at the bounds b_j where the design density leaves (M - j) / M of its mass, by a Newton iteration kept in a
# bracket: the tail of the design is decreasing in t and minus its derivative is the design density.
function strata_survival(M, alpha, profile::NTuple{P, Float64}) where {P}
    iszero(alpha) && return [(M - j) / M for j = 0:M]
    orders = ntuple(identity, Val(P))
    roots = map(hermite_roots, orders)
    scales = map((n, w) -> w / sqrt(factorial(n)), orders, profile)
    score_tail(t) = sum(map((n, r, c) -> c * hermite_tail(n, r, t), orders, roots, scales))
    score(t) = sum(map((n, c) -> c * abs(hermite(n, t)), orders, scales))
    mass = score_tail(0.0)
    design_tail(t) = @muladd (1 - alpha) * half_normal_survival(t) + alpha * score_tail(t) / mass
    design_density(t) = 2 * normal_density(t) * @muladd((1 - alpha) + alpha * score(t) / mass)
    survival = zeros(M + 1)
    survival[1] = 1.0
    bound = 0.0
    for j = 1:(M-1)
        target = (M - j) / M
        lower, upper = bound, 40.0
        t = bound
        for _ = 1:200
            gap = design_tail(t) - target
            gap > 0 ? (lower = t) : (upper = t)
            step = t + gap / design_density(t)
            step = lower < step < upper ? step : (lower + upper) / 2
            converged = abs(step - t) <= 4 * eps(max(1.0, t))
            t = step
            converged && break
        end
        bound = t
        survival[j+1] = half_normal_survival(t)
    end
    return survival
end

# The buffers of the normals and uniforms of a path, and of every stratum the lower bound and the width of its image in
# the lower tail, Φ(-|z|) = P(|Z| > |z|) / 2, in the floating point type of the paths (#45).
@noinline function init_lrm_vec(x::VibratoMonteCarloStratified, ::Any, paths)
    U = rng_type(paths)
    survival = x.survival
    lower = U.(@view(survival[2:end]) ./ 2)
    width = U.((@view(survival[1:(end-1)]) .- @view(survival[2:end])) ./ 2)
    return (similar(lower), similar(lower), lower, width)
end

# The rule runs on the host only (#103): refused when the method is built, not deep in a device kernel.
check_inner(::Any, ::Any) = nothing
check_inner(::CudaConfig, ::VibratoMonteCarloStratified) = throw(ArgumentError("VibratoMonteCarloStratified does not support CudaMode: use VibratoMonteCarloGaussLegendre or VibratoMonteCarloStandard"))
