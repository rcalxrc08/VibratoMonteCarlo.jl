# The Gaussian inner rules on blocks of paths, on the host: the same integrals as lrm_interface_vec!, one node at a time
# over a block of paths instead of one path at a time over its nodes. The inner loop runs over the paths, on plain
# floats, without a branch, so that it vectorizes: that is what makes Float32 faster than Float64 (#77).
#
# The density weight of a path at the node z is v_mod(log_density) = exp(α + β z + γ z²), where α, β and γ have value zero
# and carry the derivatives of mu and sigma. It expands in powers of z, and with numbers that carry derivatives up to the
# order N the coefficients c_k vanish above k = 2N (each power of z² takes one factor of value zero). Hence
#     Σ_i w_i ((p_i - b) weight(z_i) + b) = b Σ_i w_i + Σ_{k ≤ 2N} c_k M_k,   M_k = Σ_i w_i (p_i - b) z_i^k,
# p_i the payoff at the node and b the baseline, all values: the moments M_k are sums of floats, and the derivatives enter
# once per path, in the c_k, not once per node. Exact, not a truncation: N is known from the number type.

# The order of the derivatives that a number type carries, or nothing when the type does not tell (TaylorSeries, whose order
# is in the value, ReverseDiff): those keep lrm_interface_vec!. Nor do the floats that Enzyme and Mooncake differentiate: table_paths.
derivative_order(::Type) = nothing
derivative_order(::Type{<:AbstractFloat}) = differentiates_floats(nothing) ? nothing : 0
# of a number of the differentiated code: Zygote, which sees a plain float too, has a rule for it (chain_rules.jl)
derivative_order(x::Number) = derivative_order(typeof(x))
raise_order(order::Int, k) = order + k
raise_order(::Nothing, _) = nothing
# The number of moments: 1 for a price, 3 for a gradient, 5 for a hessian.
moment_count(T::Type) = moment_count(derivative_order(T))
moment_count(::Nothing) = nothing
moment_count(order::Int) = Val(2 * order + 1)

const BlockRule = Union{VibratoMonteCarloStandard, VibratoMonteCarloAnalytic, VibratoMonteCarloGaussHermite, VibratoMonteCarloGaussLegendre, VibratoMonteCarloStratified}

# Paths per block: long enough for the vectorized loops, short enough for the buffers to stay in the cache. The random rules
# store the samples of a block, one per path and node: their blocks hold SAMPLE_BYTES of samples, and at least the paths
# that fit in a cache line (64 bytes), because the samples are written path by path and read node by node.
const PATH_BLOCK = 512
const SAMPLE_BYTES = 2^18
paths_per_block(::Type, ::BlockRule) = PATH_BLOCK
function paths_per_block(::Type{F}, vb_mc::Union{VibratoMonteCarloStandard, VibratoMonteCarloStratified}) where {F}
    return clamp(SAMPLE_BYTES ÷ (sizeof(F) * vb_mc.Nsim_lrm), 64 ÷ sizeof(F), PATH_BLOCK)
end

# The coefficients c_0, ..., c_{K-1} of the weight of a path: the series of exp(α + β z + γ z²) satisfies
# k c_k = β c_{k-1} + 2γ c_{k-2}, from its derivative (β + 2γ z) times itself. What depends on sigma only comes from
# sigma_terms, once per block when the paths share sigma. Inlined: the calls and their tuples of AD numbers took 48 ns per path
# instead of 3 (gradient in two inputs, 2026-12-23).
@inline @muladd function score_coefficients(mu, (sigma, log_sigma, ρ, two_γ), ::Val{K}) where {K}
    δ = (innermost_value(mu) - mu) / sigma
    c_0 = v_mod(-log_sigma - δ * δ / 2)
    return (c_0, score_terms(zero(c_0), c_0, -δ * ρ, two_γ, 1, Val(K - 1))...)
end
function sigma_terms(sigma)
    ρ = innermost_value(sigma) / sigma
    return sigma, log(sigma), ρ, derivative_part(-ρ * ρ)
end
@inline score_terms(c_2, c_1, β, two_γ, k, ::Val{0}) = ()
@inline @muladd function score_terms(c_2, c_1, β, two_γ, k, ::Val{n}) where {n}
    c = (β * c_1 + two_γ * c_2) / k
    return (c, score_terms(c_1, c, β, two_γ, k + 1, Val(n - 1))...)
end
derivative_part(x) = x - innermost_value(x)

# The value of a node, the same for every path (a number) or one per path (a vector)
at(x::Number, j) = x
Base.@propagate_inbounds at(x::AbstractVector, j) = x[j]

# The sums of one strike over the nodes, one entry per path of the block: M_k, Σ w and the baseline.
struct BlockMoments{K, V}
    moments::NTuple{K, V}
    mass::V
    baseline::V
end
BlockMoments{F}(::Val{K}, n) where {F, K} = BlockMoments(ntuple(_ -> Vector{F}(undef, n), Val(K)), Vector{F}(undef, n), Vector{F}(undef, n))

# all zero, with no baseline
start_moments!(sums::BlockMoments) = (foreach(M -> fill!(M, 0), sums.moments); fill!(sums.mass, 0); fill!(sums.baseline, 0); nothing)
function start_block!(sums::BlockMoments, mu, option)
    start_moments!(sums)
    @inbounds for j in eachindex(mu)
        sums.baseline[j] = payout_f(mu[j], option)
    end
    return nothing
end
# One node of weight w at the prices `price`, for every path of the block. ivdep, which the hessians need to stay fast, only
# where the payoff is inferred: a payoff that is a Union (a Float64 or a dual, when only the maturity is a dual number) sits in
# one memory slot that Julia reuses at every path, and ivdep tells LLVM that no memory is shared. With AVX-512 the paths of
# a vector then all read the payoff of the last one (#136, D-019, JuliaLang/julia#66221: one loop again when it is fixed).
function add_node!(sums::BlockMoments, z, w, price, option, n)
    if inferred_payoff(price, option)
        @inbounds @simd ivdep for j = 1:n
            add_path!(sums, j, at(z, j), at(w, j), payout_s(price[j], option))
        end
    else
        @inbounds @simd for j = 1:n
            add_path!(sums, j, at(z, j), at(w, j), payout_s(price[j], option))
        end
    end
    return nothing
end
# known to the compiler: one of the two loops is compiled
inferred_payoff(price, option) = isconcretetype(Base.promote_op(payout_number, eltype(price), typeof(option)))
# Without derivatives the price needs only Σ w p, where the baseline cancels.
Base.@propagate_inbounds function add_path!(sums::BlockMoments{1}, j, z, w, p)
    M = only(sums.moments)
    M[j] = muladd(w, p, M[j])
    return nothing
end
Base.@propagate_inbounds function add_path!(sums::BlockMoments, j, z, w, p)
    sums.mass[j] += w
    return add_powers!(sums.moments, j, w * (p - sums.baseline[j]), z)
end
@inline add_powers!(::Tuple{}, j, q, z) = nothing
Base.@propagate_inbounds function add_powers!(moments::Tuple, j, q, z)
    moments[1][j] += q
    return add_powers!(Base.tail(moments), j, q * z, z)
end

# The buffers of a block: the values of mu and sigma (one for every path or one each), and per path the node, its weight,
# the price at the node and the bounds of a Gauss-Legendre piece.
struct BlockBuffers{V, M, S}
    mu::M
    sigma::S
    z::V
    w::V
    price::V
    lower::V
    upper::V
end
function BlockBuffers{F}(mu, sigma) where {F}
    buffer() = Vector{F}(undef, length(mu))
    return BlockBuffers(mu, sigma, buffer(), buffer(), buffer(), buffer(), buffer())
end
block_of(x::Number, paths) = x
block_of(x::AbstractVector, paths) = view(x, paths)

# BranchFreeMath.exp called directly, always inlined: a call left in the loop keeps it scalar.
function node_prices!(price, z, mu, sigma)
    @inbounds @simd ivdep for j in eachindex(mu)
        price[j] = BranchFreeMath.exp(muladd(at(sigma, j), at(z, j), mu[j]))
    end
    return nothing
end
function add_nodes!(sums, strikes, block, z, w)
    node_prices!(block.price, z, block.mu, block.sigma)
    for (sum, strike) in zip(sums, strikes)
        add_node!(sum, z, w, block.price, strike, length(block.mu))
    end
    return nothing
end

# The nodes of a rule, over a block. Fixed nodes: the same for every path and strike.
function block_nodes!(sums, strikes, block, (z, w), mcBaseData, ::VibratoMonteCarloAnalytic)
    for i in eachindex(z, w)
        add_nodes!(sums, strikes, block, z[i], w[i])
    end
end
function block_nodes!(sums, strikes, block, (x, w), mcBaseData, ::VibratoMonteCarloGaussHermite)
    for i in eachindex(x, w)
        add_nodes!(sums, strikes, block, x[i] * sqrt2, w[i] / sqrtπ)
    end
end
# Samples drawn per path, in the order of the paths, as lrm_interface_vec! draws them (the same random numbers), then used
# sample by sample over the block.
function block_nodes!(sums, strikes, block, Z, mcBaseData, vb_mc::VibratoMonteCarloStandard)
    samples, paired = draw_block(Z, mcBaseData, length(block.mu))
    w = one(eltype(samples)) / size(samples, 2)
    for i in axes(samples, 2)
        add_samples!(sums, strikes, block, view(samples, :, i), paired ? w / 2 : w, paired)
    end
end
function draw_block(Z, mcBaseData, n)
    z, integrand = inner_samples!(Z, mcBaseData)
    samples = Matrix{eltype(z)}(undef, n, length(z))
    store_samples!(samples, 1, z)
    for j = 2:n
        store_samples!(samples, j, first(inner_samples!(Z, mcBaseData)))
    end
    return samples, integrand === integrand_lrm_vec_anti
end
function store_samples!(samples, j, z)
    @inbounds for i in eachindex(z)
        samples[j, i] = z[i]
    end
    return nothing
end
function block_nodes!(sums, strikes, block, Z, mcBaseData, ::VibratoMonteCarloStratified)
    z, w = stratified_samples!(Z, mcBaseData)
    samples = Matrix{eltype(z)}(undef, length(block.mu), length(z))
    store_samples!(samples, 1, z)
    for j = 2:length(block.mu)
        store_samples!(samples, j, first(stratified_samples!(Z, mcBaseData)))
    end
    for i in axes(samples, 2)
        add_samples!(sums, strikes, block, view(samples, :, i), w[i], true)
    end
end
# A sample per path, with its reflection of the same weight when paired.
function add_samples!(sums, strikes, block, z, w, paired)
    add_nodes!(sums, strikes, block, z, w)
    paired || return nothing
    @. block.z = -z
    return add_nodes!(sums, strikes, block, block.z, w)
end
# Gauss-Legendre: the pieces, hence the nodes, depend on the path and on the strike.
function block_nodes!(sums, strikes, block, rule, mcBaseData, ::VibratoMonteCarloGaussLegendre)
    mu, sigma = block.mu, block.sigma
    z_min = -convert(eltype(block.z), GAUSS_LEGENDRE_Z)
    for (sum, strike) in zip(sums, strikes)
        fill!(block.lower, z_min)
        for p in singular_points(strike)
            @. block.upper = clamp((p - mu) / sigma, z_min, sigma - z_min)
            add_piece!(sum, strike, block, rule)
            copyto!(block.lower, block.upper)
        end
        @. block.upper = sigma - z_min
        add_piece!(sum, strike, block, rule)
    end
end
function add_piece!(sum, strike, block, (x, w))
    for i in eachindex(x, w)
        legendre_node!(block, x[i], w[i])
        add_node!(sum, block.z, block.w, block.price, strike, length(block.mu))
    end
    return nothing
end
# The node x of [-1, 1] on the piece of every path, with the normal density in its weight, and the price there.
function legendre_node!(block, x, w)
    mu, sigma, z, weights, price, lower, upper = block.mu, block.sigma, block.z, block.w, block.price, block.lower, block.upper
    @inbounds @simd ivdep for j in eachindex(mu)
        h = (upper[j] - lower[j]) / 2
        z_j = muladd(h, x, (lower[j] + upper[j]) / 2)
        z[j] = z_j
        weights[j] = w * h * BranchFreeMath.exp(log_density_default(z_j))
        price[j] = BranchFreeMath.exp(muladd(at(sigma, j), z_j, mu[j]))
    end
    return nothing
end

# The strikes of an option, itself, or of a smile, and the result: a vector, or a matrix of paths × strikes, as on the device.
option_strikes(option) = (option,)
option_strikes(smile::FinancialMonteCarlo.AbstractSmile) = map_strikes(identity, smile)
path_values(::Type{T}, option, n) where {T} = Vector{T}(undef, n)
path_values(::Type{T}, smile::FinancialMonteCarlo.AbstractSmile, n) where {T} = Matrix{T}(undef, n, length(smile.K))

function moment_paths(mu, sigma, args, mcBaseData, vb_mc::BlockRule, count::Val)
    values = path_values(promote_type(eltype(mu), eltype(sigma)), args.option, length(mu))
    foreach_block(mu, sigma, args, mcBaseData, vb_mc, count) do sums, paths
        finish_block!(view(values, paths, ntuple(_ -> :, Val(ndims(values) - 1))...), sums, view(mu, paths), block_of(sigma, paths), count)
    end
    return values
end
# f(sums, paths) of every block of paths, with the sums of each strike over the nodes: values only
function foreach_block(f::F, mu, sigma, args, mcBaseData, vb_mc::BlockRule, count::Val) where {F}
    v_mu, v_sigma = innermost_value.(mu), innermost_value.(sigma)
    U = promote_type(eltype(v_mu), eltype(v_sigma))
    strikes = option_strikes(args.option)
    for paths in Iterators.partition(eachindex(mu), paths_per_block(U, vb_mc))
        block = BlockBuffers{U}(view(v_mu, paths), block_of(v_sigma, paths))
        sums = map(_ -> BlockMoments{U}(count, length(paths)), strikes)
        foreach((sum, strike) -> start_block!(sum, block.mu, strike), sums, strikes)
        block_nodes!(sums, strikes, block, args.Z, mcBaseData, vb_mc)
        f(sums, paths)
    end
    return nothing
end
# b Σ w + Σ_k c_k M_k: the coefficients of a path serve every strike.
function finish_block!(values, sums, mu, sigma, ::Val{1})
    foreach((k, sum) -> copyto!(view(values, :, k), only(sum.moments)), eachindex(sums), sums)
end
function finish_block!(values, sums, mu, sigma, count::Val)
    shared = shared_terms(sigma)
    @inbounds for j in eachindex(mu)
        c = score_coefficients(mu[j], path_terms(shared, sigma, j), count)
        for (k, sum) in enumerate(sums)
            values[j, k] = muladd(sum.baseline[j], sum.mass[j], moment_sum(c, sum.moments, j))
        end
    end
end
shared_terms(sigma::Number) = sigma_terms(sigma)
shared_terms(::AbstractVector) = nothing
path_terms(shared::Tuple, sigma, j) = shared
Base.@propagate_inbounds path_terms(::Nothing, sigma, j) = sigma_terms(sigma[j])
Base.@propagate_inbounds moment_sum(c::Tuple{Any}, moments, j) = c[1] * moments[1][j]
Base.@propagate_inbounds moment_sum(c::Tuple, moments, j) = muladd(c[1], moments[1][j], moment_sum(Base.tail(c), Base.tail(moments), j))

# The floats that Mooncake and Enzyme differentiate: the moments are values, a constant for both (CONSTANTS), and what they
# differentiate is the last sum, once per path and strike instead of once per node. The order is not in the type, so the
# table has the moments of FLOAT_ORDER derivatives: a gradient, a Hessian and one order more.
const FLOAT_ORDER = 3
function table_paths(mu, sigma, args, mcBaseData, vb_mc::BlockRule)
    count = Val(2 * FLOAT_ORDER + 1)
    table = moment_table(mu, sigma, args, mcBaseData, vb_mc, count)
    values = path_values(promote_type(eltype(mu), eltype(sigma)), args.option, length(mu))
    sum_table!(values, table, mu, sigma, count)
    return values
end
# paths × strikes × (b Σ w, M_0, M_1, ...): one array, since Mooncake's zero_derivative fails on a tuple of them
moment_table(mu, sigma, args, mcBaseData, vb_mc, count) = natively(fill_table, mu, sigma, args, mcBaseData, vb_mc, count)
# f compiled by Julia alone, also when Enzyme compiles the caller: in its pipeline the loops over the paths do not vectorize
# (the constant part of a gradient took 74 ms instead of 15).
natively(f::F, args::Vararg{Any, N}) where {F, N} = Base.inferencebarrier(f)(args...)::Base.promote_op(f, map(typeof, args)...)
function fill_table(mu, sigma, args, mcBaseData, vb_mc, count::Val{K}) where {K}
    table = Array{promote_type(eltype(mu), eltype(sigma)), 3}(undef, length(mu), length(option_strikes(args.option)), K + 1)
    foreach_block(mu, sigma, args, mcBaseData, vb_mc, count) do sums, paths
        for (k, sum) in enumerate(sums)
            @views @. table[paths, k, 1] = sum.baseline * sum.mass
            store_moments!(table, sum, paths, k, 1)
        end
    end
    return table
end
# the moments of the paths, in the slots after `first` of the last dimension
store_moments!(table, sum, paths, k, first) = foreach((i, moment) -> copyto!(view(table, paths, k, first + i), moment), eachindex(sum.moments), sum.moments)
function sum_table!(values, table, mu, sigma, count::Val)
    shared = shared_terms(sigma)
    @inbounds for j in eachindex(mu)
        c = score_coefficients(mu[j], path_terms(shared, sigma, j), count)
        for k in axes(table, 2)
            values[j, k] = table[j, k, 1] + table_sum(c, table, j, k, 2)
        end
    end
    return nothing
end
Base.@propagate_inbounds table_sum(c::Tuple{Any}, table, j, k, i) = c[1] * table[j, k, i]
Base.@propagate_inbounds table_sum(c::Tuple, table, j, k, i) = muladd(c[1], table[j, k, i], table_sum(Base.tail(c), table, j, k, i + 1))
