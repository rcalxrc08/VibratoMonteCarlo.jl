function log_density_default(x)
    return (x^2 + log2π) / (-2)
end
# log(sigma) can be passed in: it is the same for every node of a path, and computing it at every node took 15-30% of
# the inner integration (#78).
log_density(x_in, mu, sigma) = log_density(x_in, mu, sigma, log(sigma))
function log_density(x_in, mu, sigma, log_sigma)
    x = (x_in - mu) / sigma
    return log_density_default(x) - log_sigma
end

# eps of the float behind x: TaylorSeries does not define eps on its types.
eps_value(x) = eps(typeof(innermost_value(x)))

# Whether derivatives can flow through x. Mooncake and Enzyme differentiate floats (differentiates_floats, 01_methods), and
# so does Zygote, by its rules of this function and of v_mod (chain_rules.jl).
carries_derivatives(::Any) = true
carries_derivatives(::Integer) = false
carries_derivatives(::AbstractFloat) = differentiates_floats(nothing)

"""
    v_mod(x)

Returns the modified values of derivatives in order to automatically implement faa di bruno formula.
"""
function v_mod(x)
    return exp(x - innermost_value(x))
end
v_mod(x::AbstractFloat) = differentiates_floats(nothing) ? exp(x - innermost_value(x)) : one(x)

# the payoff at a price s (a value), and at a log price z
payout_s(s, eu_opt) = innermost_value(payout_number(s, eu_opt))
payout_f(z, eu_opt) = payout_s(exp(z), eu_opt)
# the payoff as the option gives it, of the number type of its fields: a Union when only the maturity is a dual number (#136)
payout_number(s, eu_opt) = FinancialMonteCarlo.payout(s, eu_opt)

# One strike of a smile. Its payoff is FinancialMonteCarlo's payout_strike, the formula a smile and its single options
# share: a smile is integrated strike by strike, without a vector of options per path nor the payoffs of the whole smile
# at every node (#42, #74). Isbits, so it also enters a GPU broadcast.
struct SmileStrike{O, K_}
    K::K_
    isCall::Bool
end
# a scalar in broadcasts, as FinancialMonteCarlo's options: the device kernels broadcast over the paths, not the strike
Base.broadcastable(strike::SmileStrike) = Ref(strike)
# f of every strike of the smile, in a vector: the only allocation of a smile per path
map_strikes(f::F, smile::FinancialMonteCarlo.AbstractSmile{O}) where {F, O} = map((K, isCall) -> f(SmileStrike{O, typeof(K)}(K, isCall)), smile.K, smile.isCall)
payout_number(s, strike::SmileStrike{O}) where {O} = FinancialMonteCarlo.payout_strike(s, strike.K, strike.isCall, O)
# The density integrates to one for any parameter, so the score terms in v_mod have zero mean and a constant baseline
# (the payoff at the centre of the density, with no derivative) can be subtracted from the payoff and added back:
# the value is unchanged, the derivatives only see payoff - baseline, which removes the baseline times the integration
# error of the score terms (the noise or the bias of the inner integration).
integrand_lrm_base(log_s, log_density_val, eu_opt, baseline) = @muladd (payout_f(log_s, eu_opt) - baseline) * v_mod(log_density_val) + baseline

# A smile on shared nodes (#87): of the integrand, only the payoff and the baseline depend on the strike. At the nodes
# z_adj of a path the prices exp(z_adj) (values) and the density weights v_mod(log_density) (the derivatives) are computed
# once for the whole smile, then each strike adds its payoff and one multiply-add per node: integrand_lrm_base term by
# term, in the same order. Two vectors per path, against one log_density, v_mod and exp per node and strike.
function smile_node_terms(z_adj, mu, sigma, log_sigma)
    prices = map(exp, z_adj)
    weights = map(z -> v_mod(log_density(z, mu, sigma, log_sigma)), z_adj)
    return prices, weights
end
node_points(z, mu, sigma) = (v_mu = innermost_value(mu); v_sigma = innermost_value(sigma); map(z_i -> @muladd(v_mu + v_sigma * z_i), z))
smile_term(price, weight, strike, baseline) = @muladd (payout_s(price, strike) - baseline) * weight + baseline
# Σ_i w_i integrand_i of every strike from the terms of the nodes, and the mean (the samples of Standard).
function smile_node_sums(prices, weights, w, mu, smile)
    return map_strikes(smile) do strike
        baseline = payout_f(innermost_value(mu), strike)
        return sum(i -> w[i] * smile_term(prices[i], weights[i], strike, baseline), eachindex(prices, weights, w))
    end
end
function smile_node_means(prices, weights, mu, smile)
    return map_strikes(smile) do strike
        baseline = payout_f(innermost_value(mu), strike)
        return mean(i -> smile_term(prices[i], weights[i], strike, baseline), eachindex(prices, weights))
    end
end

# The arguments of the integrand of one path, with what depends only on the path computed once, not at every node
# (#78): log(sigma) of the density and the baseline, the payoff at the centre (values only).
struct IntegrandArguments{num_1, num_2, num_3, num_4, num_5}
    mu::num_1
    sigma::num_2
    option::num_3
    log_sigma::num_4
    baseline::num_5
    function IntegrandArguments(a::num_1, b::num_2, c::num_3) where {num_1, num_2, num_3}
        log_sigma = log(b)
        baseline = payout_f(innermost_value(a), c)
        return new{num_1, num_2, num_3, typeof(log_sigma), typeof(baseline)}(a, b, c, log_sigma, baseline)
    end
end

Base.broadcastable(x::IntegrandArguments) = Ref(x)

function integrand_lrm_vec(z, args)
    mu = args.mu
    sigma = args.sigma
    eu_opt = args.option
    z_adj = @muladd innermost_value(mu) + innermost_value(sigma) * z
    return integrand_lrm_base(z_adj, log_density(z_adj, mu, sigma, args.log_sigma), eu_opt, args.baseline)
end

function integrand_lrm_vec_anti(z, args)
    mu = args.mu
    sigma = args.sigma
    eu_opt = args.option
    v_value_mu = innermost_value(mu)
    v_value_sigma = innermost_value(sigma)
    baseline = args.baseline
    log_sigma = args.log_sigma
    z_scaled = v_value_sigma * z
    z_adj_p = v_value_mu + z_scaled
    res_p = integrand_lrm_base(z_adj_p, log_density(z_adj_p, mu, sigma, log_sigma), eu_opt, baseline)
    z_adj_m = v_value_mu - z_scaled
    res_m = integrand_lrm_base(z_adj_m, log_density(z_adj_m, mu, sigma, log_sigma), eu_opt, baseline)
    return (res_m + res_p) / 2
end

# With VibratoMonteCarloStandard the inner samples are drawn again for every outer path (Z is only a buffer):
# sharing them would turn their error into a bias that does not average out over the outer paths.
# A CudaMode configuration does not land here: every caller goes through lrm_paths, whose device method draws with CURAND.
# The samples of a path are drawn once, then every option of a smile is integrated on them, one option at a time: the
# integrand of a whole smile builds its options and two vectors at every sample (12 allocations per sample, #74).
function lrm_interface_vec!(mu, sigma, received_args, mcBaseData, ::VibratoMonteCarloStandard)
    Z, integrand = inner_samples!(received_args.Z, mcBaseData)
    return inner_mean(integrand, Z, mu, sigma, received_args.option)
end

# The inner samples of one path, in the buffer, and the integrand that uses them: antithetic pairs with AntitheticMC and
# with SobolMC (each point paired with its reflection).
inner_samples!(Z, mcBaseData::FinancialMonteCarlo.MonteCarloConfiguration) = (randn!(FinancialMonteCarlo.host_rng(mcBaseData), Z), integrand_lrm_vec)
inner_samples!(Z, mcBaseData::FinancialMonteCarlo.MonteCarloConfiguration{<:FinancialMonteCarlo.AntitheticMC}) = (randn!(FinancialMonteCarlo.host_rng(mcBaseData), Z), integrand_lrm_vec_anti)

# A mean of the integrand at the samples, without an array of its values (#74).
inner_mean(integrand::F, Z, mu, sigma, option) where {F} = mean(Base.Fix2(integrand, IntegrandArguments(mu, sigma, option)), Z)
# One per option for a smile, with the terms of the samples computed once (#87): as integrand_lrm_vec, and as
# integrand_lrm_vec_anti, with the reflected samples v_mu - v_sigma z and the mean of each pair.
function inner_mean(::typeof(integrand_lrm_vec), Z, mu, sigma, smile::FinancialMonteCarlo.AbstractSmile)
    prices, weights = smile_node_terms(node_points(Z, mu, sigma), mu, sigma, log(sigma))
    return smile_node_means(prices, weights, mu, smile)
end
function inner_mean(::typeof(integrand_lrm_vec_anti), Z, mu, sigma, smile::FinancialMonteCarlo.AbstractSmile)
    v_mu = innermost_value(mu)
    v_sigma = innermost_value(sigma)
    log_sigma = log(sigma)
    prices_p, weights_p = smile_node_terms(node_points(Z, mu, sigma), mu, sigma, log_sigma)
    prices_m, weights_m = smile_node_terms(map(z -> @muladd(v_mu - v_sigma * z), Z), mu, sigma, log_sigma)
    return map_strikes(smile) do strike
        baseline = payout_f(v_mu, strike)
        return mean(i -> (smile_term(prices_m[i], weights_m[i], strike, baseline) + smile_term(prices_p[i], weights_p[i], strike, baseline)) / 2, eachindex(prices_p, prices_m))
    end
end

# Stratified samples (#103): a new one per stratum for every path, uniform in the lower tail Φ(-|z|) of its stratum
# (1 - rand is in (0, 1], so never 0), turned into a normal z ≤ 0 and paired with its reflection. The width of a stratum
# is half its probability, so the weight of each of the two points: the sum of the pair times the width.
function stratified_samples!((Z, V, lower, width), mcBaseData)
    rand!(FinancialMonteCarlo.host_rng(mcBaseData), V)
    @muladd @. V = lower + width * (1 - V)
    return FinancialMonteCarlo.normal_quantiles!(Z, V), width
end
function lrm_interface_vec!(mu, sigma, received_args, mcBaseData, ::VibratoMonteCarloStratified)
    z, w = stratified_samples!(received_args.Z, mcBaseData)
    args = IntegrandArguments(mu, sigma, received_args.option)
    return 2 * sum(i -> w[i] * integrand_lrm_vec_anti(z[i], args), eachindex(z, w))
end

# The trapezoid rule on a uniform grid of n nodes: weights 1, 2, ..., 2, 1, to be multiplied by step / 2. A PatternVector:
# isbits, O(1) memory, on any device and under every AD backend (#69).
trapezoid_weights(n::Integer) = PatternVector(n, PaddedFillPattern(Int8(1), Int8(2), Int8(1)))

# The trapezoid rule on the uniform grid, against the standard normal density (#69), with the weights of init_lrm_vec,
# which include the density: a sum without an array of the values (#74).
function lrm_interface_vec!(mu, sigma, received_args, mcBaseData, ::VibratoMonteCarloAnalytic)
    z, w = received_args.Z
    args = IntegrandArguments(mu, sigma, received_args.option)
    return sum(i -> w[i] * integrand_lrm_vec(z[i], args), eachindex(z, w))
end

function lrm_interface_vec!(mu, sigma, received_args, mcBaseData, ::VibratoMonteCarloGaussHermite)
    Z = received_args.Z
    eu_opt = received_args.option
    x, w = Z
    args = IntegrandArguments(mu, sigma, eu_opt)
    return sum(((xj, wj),) -> integrand_lrm_vec(xj * sqrt2, args) * wj, zip(x, w)) / sqrtπ
end

"""
    singular_points(option)

Log-prices where the payoff of `option` is not smooth (the kink of a call or a put, the jump of a binary), sorted.
VibratoMonteCarloGaussLegendre splits the integral there. Payoffs without a method are integrated as smooth.
"""
singular_points(opt::Union{EuropeanOption, BinaryEuropeanOption, FinancialMonteCarlo.AmericanOption, FinancialMonteCarlo.BinaryAmericanOption}) = (innermost_value(log(opt.K)),)
singular_points(strike::SmileStrike) = (innermost_value(log(strike.K)),)
singular_points(::Any) = ()

# ∫_{za}^{zb} of the integrand against the standard normal density, with the Gauss-Legendre nodes x and weights w of [-1, 1].
function gauss_legendre_segment(za, zb, x, w, args)
    c = (za + zb) / 2
    h = (zb - za) / 2
    return sum(begin
        z = @muladd c + h * x[j]
        w[j] * h * exp(log_density_default(z)) * integrand_lrm_vec(z, args)
    end for j in eachindex(x))
end

segment_bounds(z_min, cuts::Tuple, z_max) = (z_min, cuts..., z_max)
segment_bounds(z_min, cuts::AbstractVector, z_max) = [z_min; cuts; z_max]
segment_starts(bounds::Tuple) = Base.front(bounds)
segment_ends(bounds::Tuple) = Base.tail(bounds)
segment_starts(bounds::AbstractVector) = @view bounds[1:(end-1)]
segment_ends(bounds::AbstractVector) = @view bounds[2:end]

function lrm_interface_vec!(mu, sigma, received_args, mcBaseData, ::VibratoMonteCarloGaussLegendre)
    x, w = received_args.Z
    eu_opt = received_args.option
    args = IntegrandArguments(mu, sigma, eu_opt)
    v_value_mu = innermost_value(mu)
    v_value_sigma = innermost_value(sigma)
    # A payoff linear in S grows like exp(sigma * z), and exp(sigma * z) * φ(z) = exp(sigma^2 / 2) * φ(z - sigma):
    # its mass is centred at sigma, so the upper bound is moved by sigma (with ±GAUSS_LEGENDRE_Z volga was 4e-9 off at sigma = 0.45).
    # in the type of sigma, so that Float32 paths stay Float32 (#45)
    z_min = -convert(typeof(v_value_sigma), GAUSS_LEGENDRE_Z)
    z_max = v_value_sigma - z_min
    # The singular points in standard deviations (from values only, so they carry no derivative), still sorted.
    # Outside the bounds the payoff is smooth on the whole range and the piece is skipped.
    cuts = map(p -> clamp((p - v_value_mu) / v_value_sigma, z_min, z_max), singular_points(eu_opt))
    bounds = segment_bounds(z_min, cuts, z_max)
    # A piece of zero length (a cut clamped to a bound) contributes zero, its half-width multiplying every term: no filter,
    # whose sum cannot be inferred. A tuple for an option (its length is known), a vector for a smile.
    return sum(map((za, zb) -> gauss_legendre_segment(za, zb, x, w, args), segment_starts(bounds), segment_ends(bounds)))
end

using Sobol
# Inner samples from a one dimensional Sobol sequence (cld(Nsim_lrm, 2) uniforms, each point paired with its reflection),
# randomly shifted modulo 1 for every outer path (Cranley-Patterson rotation): each path gets an unbiased estimate
# and their errors are independent.
@noinline function init_lrm_vec(x::VibratoMonteCarloStandard, ::FinancialMonteCarlo.SobolConfig, paths)
    seq = SobolSeq(1)
    U = [rng_type(paths)(only(next!(seq))) for _ = 1:cld(x.Nsim_lrm, 2)]
    return (U, similar(U), similar(U))
end

# The normals from FinancialMonteCarlo's normal_quantiles! (AS241 in two passes, FinancialMonteCarlo#96): it reads the
# uniforms after writing the normals, so the shifted uniforms go to a buffer of their own.
function inner_samples!((U, Z, V), mcBaseData::FinancialMonteCarlo.SobolConfig)
    shift = rand(FinancialMonteCarlo.host_rng(mcBaseData))
    @. V = mod(U + shift, 1)
    return FinancialMonteCarlo.normal_quantiles!(Z, V), integrand_lrm_vec_anti
end

# Inner expectation of every outer path: on blocks of paths when the number type tells the order of its derivatives
# (path_blocks.jl), otherwise one lrm_interface_vec! per path.
lrm_paths(mu, sigma, args, mcBaseData, vb_mc) = host_paths(mu, sigma, args, mcBaseData, vb_mc, moment_count(promote_type(eltype(mu), eltype(sigma))))
host_paths(mu, sigma, args, mcBaseData, vb_mc, _) = @. lrm_interface_vec!(mu, sigma, args, mcBaseData, vb_mc)
host_paths(mu, sigma, args, mcBaseData, vb_mc::BlockRule, count::Val) = moment_paths(mu, sigma, args, mcBaseData, vb_mc, count)
# the floats of Mooncake and Enzyme
host_paths(mu::AbstractVector{<:AbstractFloat}, sigma::Union{AbstractFloat, AbstractVector{<:AbstractFloat}}, args, mcBaseData, vb_mc::BlockRule, ::Nothing) = table_paths(mu, sigma, args, mcBaseData, vb_mc)

# On the GPU a path cannot run the loops of lrm_interface_vec!, and the configuration (with its CPU rng) cannot enter a
# kernel: the integrand is evaluated on a matrix of paths × nodes in one broadcast, then reduced along the nodes. The
# nodes go to the device with one copy. A smile gives one column per option, on the same inner samples.
lrm_paths(mu::AbstractVector, sigma, args, mcBaseData::CudaConfig, vb_mc) = device_paths(mu, sigma, device_samples(mu, args.Z, mcBaseData, vb_mc), args.option, vb_mc)
device_paths(mu, sigma, samples, option, vb_mc) = device_option_paths(mu, sigma, samples, option, vb_mc)
device_paths(mu, sigma, samples, smile::FinancialMonteCarlo.AbstractSmile, vb_mc) = reduce(hcat, map_strikes(strike -> device_option_paths(mu, sigma, samples, strike, vb_mc), smile))

node_row(mu, x) = permutedims(copyto!(similar(mu, rng_type(mu), length(x)), collect(rng_type(mu), x)))
# The nodes as a row on the device of the configuration, in the floating point type of mu: a column of paths, or a scalar
# (one point, PureLRM), which broadcasts against the row (#84).
device_row(mcBaseData, mu, x) = (U = rng_type(mu); permutedims(copyto!(FinancialMonteCarlo.draw_buffer(mcBaseData, U, length(x)), collect(U, x))))
device_samples(mu, Z, mcBaseData, ::VibratoMonteCarloGaussLegendre) = (device_row(mcBaseData, mu, Z[1]), device_row(mcBaseData, mu, Z[2]))
device_samples(mu, (z, w), mcBaseData, ::VibratoMonteCarloAnalytic) = (device_row(mcBaseData, mu, z), device_row(mcBaseData, mu, w))
device_samples(mu, Z, mcBaseData, ::VibratoMonteCarloGaussHermite) = (device_row(mcBaseData, mu, Z[1] .* sqrt2), device_row(mcBaseData, mu, Z[2]))
# Fresh inner samples for every path, as on the CPU, from the CURAND generator seeded by set_seed!, and antithetic pairs
# with AntitheticMC.
device_samples(mu, Z, mcBaseData, vb_mc::VibratoMonteCarloStandard) = (randn!(reshape(FinancialMonteCarlo.draw_buffer(mcBaseData, rng_type(mu), length(mu) * vb_mc.Nsim_lrm), length(mu), vb_mc.Nsim_lrm)), mcBaseData.sampling isa FinancialMonteCarlo.AntitheticMC)

# One point (PureLRM, #84): a scalar mu, its value (one per option for a smile). On the host the integration of a path; on
# the device the scalar broadcast against the row of nodes, reduced along them.
point_value(mu::Number, sigma, args, mcBaseData, vb_mc) = lrm_interface_vec!(mu, sigma, args, mcBaseData, vb_mc)
point_value(mu::Number, sigma, args, mcBaseData::CudaConfig, vb_mc) = point_of(device_paths(mu, sigma, device_samples(mu, args.Z, mcBaseData, vb_mc), args.option, vb_mc))
point_of(x::AbstractVector) = only(to_host(x))
point_of(x::AbstractMatrix) = vec(to_host(x))

# The arguments of the integrand, one per path (a column), so that log(sigma) and the baseline are computed once per
# path, not at every entry of the matrix (#78).
path_arguments(mu, sigma, option) = @. IntegrandArguments(mu, sigma, option)
weighted_integrand(z, args) = exp(log_density_default(z)) * integrand_lrm_vec(z, args)
sum_nodes(f) = vec(sum(f; dims = 2))

function device_option_paths(mu, sigma, (x, w), option, ::VibratoMonteCarloGaussLegendre)
    # The same pieces as lrm_interface_vec!: an empty piece has zero width, so it adds zero instead of being skipped.
    v_mu = innermost_value.(mu)
    v_sigma = innermost_value.(sigma)
    z_min = -convert(eltype(v_sigma), GAUSS_LEGENDRE_Z)
    z_max = @. v_sigma - z_min
    cuts = map(p -> (@. clamp((p - v_mu) / v_sigma, z_min, z_max)), singular_points(option))
    # The bounds mix scalars (z_min, and z_max for a scalar sigma) and columns over the paths (the cuts): pieces taken by
    # map over the front and the tail of the tuple, as on the host, are inferred; bounds[i] with i known at run time is not.
    bounds = segment_bounds(z_min, cuts, z_max)
    args = path_arguments(mu, sigma, option)
    return sum(map((za, zb) -> sum_nodes(@muladd @. w * (zb - za) / 2 * weighted_integrand((za + zb) / 2 + (zb - za) / 2 * x, args)), segment_starts(bounds), segment_ends(bounds)))
end
device_option_paths(mu, sigma, (z, w), option, ::VibratoMonteCarloAnalytic) = sum_nodes(@. integrand_lrm_vec(z, $(path_arguments(mu, sigma, option))) * w)
device_option_paths(mu, sigma, (x, w), option, ::VibratoMonteCarloGaussHermite) = sum_nodes(@. integrand_lrm_vec(x, $(path_arguments(mu, sigma, option))) * w) / sqrtπ
function device_option_paths(mu, sigma, (Z, antithetic), option, ::VibratoMonteCarloStandard)
    args = path_arguments(mu, sigma, option)
    f = antithetic ? (@. integrand_lrm_vec_anti(Z, args)) : (@. integrand_lrm_vec(Z, args))
    return vec(mean(f; dims = 2))
end

# A smile on shared nodes (#87): the prices and the density weights of the paths × nodes once, then per strike a
# broadcast of its payoff and a reduction along the nodes, one column per strike. Gauss-Legendre (nodes per strike) keeps
# one device_option_paths per strike.
function device_node_terms(z_adj, mu, sigma)
    log_sigma = log.(sigma)
    return exp.(z_adj), (@. v_mod(log_density(z_adj, mu, sigma, log_sigma)))
end
device_node_points(Z, mu, sigma) = (v_mu = innermost_value.(mu); v_sigma = innermost_value.(sigma); @. muladd(v_sigma, Z, v_mu))
device_baseline(mu, strike) = @. payout_f(innermost_value(mu), strike)
function device_smile_sums(mu, (prices, weights), w, smile)
    return reduce(hcat, map_strikes(smile) do strike
        baseline = device_baseline(mu, strike)
        return sum_nodes(@. w * smile_term(prices, weights, strike, baseline))
    end)
end
function device_paths(mu, sigma, (z, w), smile::FinancialMonteCarlo.AbstractSmile, ::VibratoMonteCarloAnalytic)
    return device_smile_sums(mu, device_node_terms(device_node_points(z, mu, sigma), mu, sigma), w, smile)
end
function device_paths(mu, sigma, (x, w), smile::FinancialMonteCarlo.AbstractSmile, ::VibratoMonteCarloGaussHermite)
    return device_smile_sums(mu, device_node_terms(device_node_points(x, mu, sigma), mu, sigma), w, smile) ./ sqrtπ
end
function device_paths(mu, sigma, (Z, antithetic), smile::FinancialMonteCarlo.AbstractSmile, ::VibratoMonteCarloStandard)
    if !antithetic
        prices, weights = device_node_terms(device_node_points(Z, mu, sigma), mu, sigma)
        return reduce(hcat, map_strikes(smile) do strike
            baseline = device_baseline(mu, strike)
            return vec(mean(@. smile_term(prices, weights, strike, baseline); dims = 2))
        end)
    end
    v_mu = innermost_value.(mu)
    v_sigma = innermost_value.(sigma)
    prices_p, weights_p = device_node_terms(device_node_points(Z, mu, sigma), mu, sigma)
    prices_m, weights_m = device_node_terms((@muladd @. v_mu - v_sigma * Z), mu, sigma)
    return reduce(hcat, map_strikes(smile) do strike
        baseline = device_baseline(mu, strike)
        return vec(mean(@. (smile_term(prices_m, weights_m, strike, baseline) + smile_term(prices_p, weights_p, strike, baseline)) / 2; dims = 2))
    end)
end
