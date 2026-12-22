using FinancialMonteCarlo, Random, Distributions;

# The subordinator G_T of VG and NIG, for VibratoSaltando and ConditionalSaltando: X_T given G_T is Gaussian.

# Stirling series, after shifting the argument above 16 with Γ(x + 1) = x Γ(x). Only elementary functions, because
# DualNumbers, HyperDualNumbers and TaylorSeries do not define loggamma. The constants are in the floating point type of
# x (rationals and `log2π` converted to it, #70): a Float32 argument stays Float32.
@muladd function log_gamma(x)
    T = float(typeof(innermost_value(x)))
    shift = max(0, ceil(Int, 16 - innermost_value(x)))
    x_s = x + shift
    inv_x2 = inv(x_s^2)
    series = evalpoly(inv_x2, T.((1 // 12, -1 // 360, 1 // 1260, -1 // 1680, 1 // 1188, -691 // 360360, 1 // 156))) / x_s
    return (x_s - T(1 // 2)) * log(x_s) - x_s + T(log2π) / 2 + series - sum(k -> log(x + k), 0:(shift-1); init = zero(x))
end

# Log density of FinancialMonteCarlo.compute_subordinator_law(mcProcess, κ, t) at g. Distributions.logpdf would need
# loggamma (VG) and is not generic in the number type. Split into the part that does not depend on g, computed once per
# pricing (for VG a Stirling series and up to 16 logs), and the part of each path.
subordinator_log_density(p, g, t, κ) = subordinator_log_kernel(p, g, t, κ, subordinator_log_normalizer(p, t, κ))
function subordinator_log_normalizer(::VarianceGammaProcess, t, κ)
    shape = t / κ
    return -log_gamma(shape) - shape * log(κ)
end
@muladd subordinator_log_kernel(::VarianceGammaProcess, g, t, κ, c) = (t / κ - 1) * log(g) - g / κ + c
subordinator_log_normalizer(::NormalInverseGaussianProcess, t, κ) = log(t) - (log(κ) + log2π) / 2
@muladd subordinator_log_kernel(::NormalInverseGaussianProcess, g, t, κ, c) = c - (3 * log(g) + (g - t)^2 / (κ * g)) / 2

# Draws G_T and its weight. The law depends on κ and T, and a draw is not a smooth function of them (rejection samplers),
# so G_T comes from their values and the dependence goes through the density, in the same v_mod weight of the LRM step.
# Without derivatives on κ and T the weight is true, which leaves the integrand unchanged without computing the density.
# G_T and the weight are on the device of the configuration: the weight is one broadcast there (the process is isbits).
# inlined: Enzyme then needs no runtime activity for the pair of vectors it returns (#97)
@inline function simulate_subordinator(mcProcess, mcBaseData, T)
    κ = mcProcess.κ
    G_T = draw_subordinator(FinancialMonteCarlo.compute_subordinator_law(mcProcess, innermost_value(κ), innermost_value(T)), mcBaseData)
    carries_derivatives(κ) || carries_derivatives(T) || return (G_T, true)
    c = subordinator_log_normalizer(mcProcess, T, κ)
    weight = @. v_mod(subordinator_log_kernel($(Ref(mcProcess)), G_T, T, κ, c))
    return (G_T, weight)
end

# Plain MC: FinancialMonteCarlo's draw of the subordinator, rand from the host generator, or on the GPU for a CuArray
# (CudaMode: a kernel draws the Gamma of VG and the inverse Gaussian of NIG, seeded from the host generator). The draws
# are in the type of the law (FinancialMonteCarlo.subordinator_type), as FinancialMonteCarlo's own subordinated paths:
# a Float32 model draws, and prices, in Float32 (#89); the kernel draws in the element type of the buffer.
@noinline function draw_subordinator(law, mcBaseData)
    G_T = FinancialMonteCarlo.draw_buffer(mcBaseData, FinancialMonteCarlo.subordinator_type(law), mcBaseData.Nsim)
    FinancialMonteCarlo.draw_subordinator!(G_T, law, mcBaseData)
    return G_T
end
# The quantiles of the antithetic and Sobol draws are computed from Float64 uniforms (a Float32 uniform is 0 with
# probability 2^-24, where cquantile is infinite) and then converted to the type of the law (#89).
in_law_type(law, G) = convert(AbstractVector{FinancialMonteCarlo.subordinator_type(law)}, G)
# G_T is one dimensional, so its antithetic pairs are the quantiles at U and 1 - U (cquantile at U), with the halves
# ordered as the paths of FinancialMonteCarlo (path_sides): the path i + Nsim / 2 pairs the path i. Nsim is even for
# AntitheticMC. FinancialMonteCarlo's own antithetic subordinated paths share the subordinator between the two halves and
# reflect the normals; here the normals are integrated out given G_T, so sharing it would give two equal halves (#29).
# The quantiles are computed on the host and uploaded: the GPU sampler of FinancialMonteCarlo is a rejection sampler,
# which cannot be paired.
@noinline function draw_subordinator(law, mcBaseData::FinancialMonteCarlo.MonteCarloConfiguration{<:FinancialMonteCarlo.AntitheticMC})
    U = rand(FinancialMonteCarlo.host_rng(mcBaseData), div(mcBaseData.Nsim, 2))
    return on_device(mcBaseData, law, in_law_type(law, vcat(quantile.(law, U), cquantile.(law, U))))
end
# G_T is one dimensional: its quantile at the points of a one dimensional Sobol sequence, skipped as in FinancialMonteCarlo.
# The sequence is sequential: on the host, then uploaded.
@noinline function draw_subordinator(law, mcBaseData::FinancialMonteCarlo.SobolConfig)
    seq = SobolSeq(1)
    skip(seq, mcBaseData.Nsim)
    return on_device(mcBaseData, law, in_law_type(law, [quantile(law, only(next!(seq))) for _ = 1:mcBaseData.Nsim]))
end

# Mean over the paths with the weight of simulate_subordinator. As in integrand_lrm_base the score terms have zero mean,
# so a baseline with no derivative can be taken out: the sample mean cuts the noise of the κ and T derivatives 3-19 times.
# x has to be discounted already: a discount outside the baseline would multiply its derivative in T by the score noise.
subordinator_mean(x, ::Bool) = mean(x)
function subordinator_mean(x::AbstractVector{<:Number}, weight::AbstractVector)
    baseline = innermost_value(mean(x))
    return mean(map((x_i, w) -> muladd(x_i - baseline, w, baseline), x, weight))
end
# On the GPU a smile is a matrix of paths × options.
subordinator_mean(x::AbstractMatrix, ::Bool) = path_mean(x)
function subordinator_mean(x::AbstractMatrix, weight::AbstractVector)
    baseline = innermost_value.(mean(x; dims = 1))
    return path_mean(@. muladd(x - baseline, weight, baseline))
end
function subordinator_mean(x::AbstractVector{<:AbstractVector}, weight::AbstractVector)
    baseline = innermost_value.(mean(x))
    return mean(map((x_i, w) -> @.(muladd(x_i - baseline, w, baseline)), x, weight))
end
