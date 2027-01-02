using LinearAlgebra

# Continuation value regressed on 1, x, x^2 (Longstaff-Schwartz), values only.
continuation_coefficients(x, y) = (x .^ (0:2)') \ y
continuation_value(α, x) = evalpoly(x, (α[1], α[2], α[3]))

# American options: see the docstring of Vibrato.
# The regressions run on the host on the values of the paths, taken there once; the smoothed payoffs (the vibrato
# expectations over one step, values only for the regressions, with derivatives for the cash flows) are computed for a
# set of paths at a time by step_payoffs, on the device of the paths in CudaMode.
function pricer(mcProcess::FinancialMonteCarlo.BaseProcess, und::FinancialMonteCarlo.AbstractUnderlying, rfCurve::FinancialMonteCarlo.AbstractZeroRateCurve, method::Vibrato, am_opt::FinancialMonteCarlo.AmericanPayoff)
    mcBaseData, vb_mc = method.mc, method.vb_mc
    seed_paths!(mcBaseData)
    # one frozen law and one discount per step serve every step: constant rates only (#68)
    r = constant_rate(rfCurve.r, "Vibrato on American options")
    constant_rate(FinancialMonteCarlo.dividend(und), "Vibrato on American options")
    T = am_opt.T
    dt = T / mcBaseData.Nstep
    S, laws = frozen_laws(mcProcess, und, rfCurve, mcBaseData, vb_mc, T)
    args = LRMInterfaceArguments(init_lrm_vec(vb_mc, mcBaseData, S), value_option(am_opt))
    exercise_idx = exercise_dates(laws, S, args, exp(-innermost_value(r) * innermost_value(dt)), innermost_value(und.S0), mcBaseData, vb_mc)
    # Cash flows with derivatives, one smoothed payoff per path at its exercise date.
    cash = step_payoffs(laws, Val(false), S, axes(S, 1), exercise_idx, args, mcBaseData, vb_mc)
    return mean(@. cash * exp(-r * dt * $(on_device(mcBaseData, mcProcess, exercise_idx))))
end

# The option on values: the payoffs are taken at values only, and with a dual number in the maturity alone FinancialMonteCarlo's
# payout is a Float64 or a dual, which keeps the loops over the paths scalar (#136). The binary payoff is inferred as it is.
value_option(am_opt) = am_opt
value_option(am_opt::AmericanOption) = AmericanOption(innermost_value(am_opt.T), innermost_value(am_opt.K), am_opt.isCall)

# The exercise date of every path, from regressions of the cash flows discounted by df per step on S / scale. Values only, a
# constant for differentiation (constants.jl): no back-end differentiates the regressions (#128). The random inner rules
# draw here, in a copy of the buffers of args: a constant writes in no argument but the generator.
@noinline function exercise_dates(laws, S, args, df, scale, mcBaseData, vb_mc)
    S_value = innermost_value.(S)
    S_value_host = to_host(S_value)
    Nsim, Nstep = size(S, 1), size(S, 2) - 1
    am_opt = args.option
    value_args = LRMInterfaceArguments(deepcopy(args.Z), am_opt)
    # the smoothed values of the paths `paths` at the column k, on the host
    smoothed_values(paths, k) = to_host(step_payoffs(laws, Val(true), S_value, paths, k, value_args, mcBaseData, vb_mc))
    # Column k of S is t_{k-1}. Each path is exercised at t_{exercise_idx}, with cash flow (at that date) cash_flow.
    exercise_idx = fill(Nstep, Nsim)
    cash_flow = smoothed_values(1:Nsim, Nstep)
    for k = (Nstep-1):-1:1
        itm = findall(i -> innermost_value(FinancialMonteCarlo.payout(S_value_host[i, k], am_opt)) > 0, 1:Nsim)
        isempty(itm) && continue
        exercise_value = df .* smoothed_values(itm, k)
        continuation = @. cash_flow[itm] * df^(exercise_idx[itm] - k + 1)
        x = S_value_host[itm, k] ./ scale
        # All the paths start from S0: the continuation value is the mean.
        fitted = k == 1 ? fill(mean(continuation), length(itm)) : continuation_value.(Ref(continuation_coefficients(x, continuation)), x)
        exercised = exercise_value .> fitted
        @views @. cash_flow[itm[exercised]] = exercise_value[exercised] / df
        @views @. exercise_idx[itm[exercised]] = k
    end
    return exercise_idx
end

# The entries (paths[j], cols[j]) of the matrix M (cols a column or one per path), gathered by linear index on the device
# of M: no scalar indexing of a GPU array.
function gather_at(M, paths, cols, mcBaseData)
    index = @. paths + $(size(M, 1)) * (cols - 1)
    return M[on_device(mcBaseData, M, collect(index))]
end

# The laws of one time step of the log price, to smooth the payoff over the step after the exercise decision: step_payoffs
# gives E[payoff(S_{t+dt}) | S_t] of the paths `paths` at the columns `cols` of S, undiscounted, with the derivatives in
# the density weight (values only with Val(true)). Lévy processes: the FFT density of the step, the same for every path.
struct FrozenFFT{L, V}
    law::L
    law_value::V
end
step_law(laws::FrozenFFT, ::Val{false}) = laws.law
step_law(laws::FrozenFFT, ::Val{true}) = laws.law_value
step_payoffs(laws::FrozenFFT, values, S, paths, cols, args, mcBaseData, vb_mc) = aug_paths(step_law(laws, values), args.option, vb_mc, gather_at(S, paths, cols, mcBaseData), mcBaseData)
# Heston: Gaussian, with the variance of the path at the start of the step.
struct FrozenHeston{R, M, N, D}
    rd::R
    V::M
    V_value::N
    dt::D
end
step_variances(laws::FrozenHeston, ::Val{false}) = (laws.rd, laws.V, laws.dt)
step_variances(laws::FrozenHeston, ::Val{true}) = (innermost_value(laws.rd), laws.V_value, innermost_value(laws.dt))
function step_payoffs(laws::FrozenHeston, values, S, paths, cols, args, mcBaseData, vb_mc)
    rd, V, dt = step_variances(laws, values)
    S_prev = gather_at(S, paths, cols, mcBaseData)
    V_prev = gather_at(V, paths, cols, mcBaseData)
    mu = @muladd @. log(S_prev) + (rd - V_prev / 2) * dt
    sigma = @. sqrt(V_prev * dt)
    return lrm_paths(mu, sigma, args, mcBaseData, vb_mc)
end

# Paths and laws of one step for the frozen method, on the device of the configuration.
function frozen_laws(mcProcess::FinancialMonteCarlo.LevyProcess, und, rfCurve, mcBaseData, vb_mc, T)
    check_fft_rule(vb_mc, mcProcess)
    f = FinancialFFT.density(mcProcess, und, rfCurve, FinancialMonteCarlo.with_mode(FFTDensityInverter(), mcBaseData.mode), T / mcBaseData.Nstep)
    S = FinancialMonteCarlo.simulate(mcProcess, und, rfCurve, mcBaseData, T)
    return S, FrozenFFT(fft_step_law(f), value_law(f))
end
function frozen_laws(mcProcess::FinancialMonteCarlo.HestonProcess, und::FinancialMonteCarlo.AbstractUnderlying, rfCurve, mcBaseData, vb_mc, T)
    dt = T / mcBaseData.Nstep
    rd = rfCurve.r - FinancialMonteCarlo.dividend(und)
    (V, S) = simulate_with_vol(mcProcess, und, rfCurve, mcBaseData, T)
    return S, FrozenHeston(rd, V, innermost_value.(V), dt)
end
frozen_laws(::FinancialMonteCarlo.BaseProcess, und, rfCurve, mcBaseData, vb_mc, T) = throw(ArgumentError("Vibrato on American options supports BlackScholesProcess, HestonProcess and Lévy processes."))

function pricer(mcProcess::BlackScholesProcess, und::FinancialMonteCarlo.AbstractUnderlying, rfCurve::FinancialMonteCarlo.AbstractZeroRateCurve, method::Vibrato, am_opt::FinancialMonteCarlo.AmericanPayoff)
    mcBaseData, vb_mc = method.mc, method.vb_mc
    seed_paths!(mcBaseData)
    # the exercise regions and the bridge steps use one rate and one dividend for every step: constant rates only (#68)
    r = constant_rate(rfCurve.r, "Vibrato on American options")
    T = am_opt.T
    Nstep = mcBaseData.Nstep
    dt = T / Nstep
    σ = mcProcess.σ
    d = constant_rate(FinancialMonteCarlo.dividend(und), "Vibrato on American options")
    S0 = und.S0
    # Pass 1: the exercise regions, from Longstaff-Schwartz on independent paths with values only.
    regions = exercise_regions(σ, S0, d, r, dt, am_opt, mcBaseData)
    # Pass 2: paths on the half steps. Column 2k is s_k = (k - 1/2) dt, the exercise date t_k = k dt is the midpoint
    # of [s_k, s_{k+1}] and given its ends log S_{t_k} is Gaussian (Brownian bridge).
    # same sampling, mode and random state (the default constructor, with every field), twice the steps
    mc_half = FinancialMonteCarlo.MonteCarloConfiguration(mcBaseData.Nsim, 2 * Nstep, mcBaseData.sampling, mcBaseData.mode, mcBaseData.rng, mcBaseData.reseed)
    S = FinancialMonteCarlo.simulate(mcProcess, und, rfCurve, mc_half, T)
    args = LRMInterfaceArguments(init_lrm_vec(vb_mc, mcBaseData, S), am_opt)
    drift = r - d - drift_correction(mcProcess)
    bridge_std = σ * sqrt(dt) / 2
    # Vibrato over the last half step for the payoff at maturity, then backwards over each exercise date, all the paths
    # at once (on the device of the paths in CudaMode).
    W = exp(-r * T) .* lrm_paths((@views @muladd @. log(S[:, 2*Nstep]) + drift * dt / 2), σ * sqrt(dt / 2), args, mcBaseData, vb_mc)
    log_right = @views log.(S[:, 2*Nstep])
    for k = (Nstep-1):-1:1
        log_left = @views log.(S[:, 2k])
        W = bridge_step(W, (@. (log_left + log_right) / 2), bridge_std, regions[k], am_opt, exp(-r * dt * k), mcBaseData)
        log_right = log_left
    end
    return mean(W)
end

# The exercise regions of the Black-Scholes model, from paths of its values. A constant for differentiation, the simulation
# of these paths included (constants.jl, #128). A maturity that is an AD number throws, as it did before.
@noinline function exercise_regions(σ, S0, d, r, dt, am_opt, mcBaseData)
    v_σ, v_S0, v_r, T = innermost_value(σ), innermost_value(S0), innermost_value(r), am_opt.T
    # The regressions index single paths: they run on the host, on values (with CudaMode the paths come to the host).
    S_policy = to_host(FinancialMonteCarlo.simulate(BlackScholesProcess(v_σ), FinancialMonteCarlo.Underlying(v_S0, innermost_value(d)), ZeroRate(v_r), mcBaseData, T))
    return regression_regions(S_policy, am_opt, exp(-v_r * dt), v_S0, v_σ * sqrt(T))
end

# Longstaff-Schwartz backward induction on values only. Returns, for each exercise date t_k, the exercise region
# {payoff > 0, payoff > continuation value} as a list of intervals in log price.
function regression_regions(S, am_opt, df, scale, width)
    Nstep = size(S, 2) - 1
    payoff(s) = innermost_value(FinancialMonteCarlo.payout(s, am_opt))
    cash_flow = payoff.(S[:, end])
    exercise_idx = fill(Nstep, size(S, 1))
    regions = Vector{Vector{Tuple{eltype(S), eltype(S)}}}(undef, Nstep - 1)
    for k = (Nstep-1):-1:1
        S_k = S[:, k+1]
        itm = findall(s -> payoff(s) > 0, S_k)
        regions[k] = Tuple{eltype(S), eltype(S)}[]
        isempty(itm) && continue
        continuation = @. cash_flow[itm] * df^(exercise_idx[itm] - k)
        α = continuation_coefficients(S_k[itm] ./ scale, continuation)
        exercised = [payoff(s) > continuation_value(α, s / scale) for s in S_k[itm]]
        @views @. cash_flow[itm[exercised]] = payoff(S_k[itm[exercised]])
        @views @. exercise_idx[itm[exercised]] = k
        exercise_gain(x) = payoff(exp(x)) > 0 ? payoff(exp(x)) - continuation_value(α, exp(x) / scale) : -one(x)
        regions[k] = positive_intervals(exercise_gain, log(scale) - 12width, log(scale) + 12width)
    end
    return regions
end

# Intervals where f > 0 on a grid of [lo, hi], with the ends refined by FinancialFFT's bracketed Brent root finder from
# the values already known at the grid points (#57; it never evaluates f outside the bracket and falls back to bisection
# where interpolation does not shrink it, so the jump of f where the payoff vanishes is found as by bisection); intervals
# touching lo or hi are unbounded, ±Inf in the type of the grid (#67).
function positive_intervals(f, lo, hi; npts = 4001)
    xs = range(lo, hi, length = npts)
    fx = f.(xs)
    inside = fx .> 0
    T = eltype(xs)
    edge(i) = FinancialFFT.brent_root(f, xs[i], xs[i+1], fx[i], fx[i+1], zero(T))
    intervals = Tuple{T, T}[]
    j = 1
    while j <= npts
        if inside[j]
            first_in = j
            while j < npts && inside[j+1]
                j += 1
            end
            push!(intervals, (first_in == 1 ? typemin(T) : edge(first_in - 1), j == npts ? typemax(T) : edge(j)))
        end
        j += 1
    end
    return intervals
end

# The Gauss-Legendre rule of the bridge and its bound in standard deviations, Float64 constants converted to the type of
# the paths where they are used, so that a Float32 model is priced in Float32 (#67).
const BRIDGE_NODES, BRIDGE_WEIGHTS = gausslegendre(48)
const BRIDGE_Z = GAUSS_LEGENDRE_Z

# ∫_{za}^{zb} h(x) q(x; m, s) dx for the Gaussian density q, with x = innermost_value(m) + innermost_value(s) z: the points carry no
# derivative, all the derivatives are in the density weight, as in lrm_interface_vec!.
function lrm_segment(za, zb, m, s, h)
    c = (za + zb) / 2
    hw = (zb - za) / 2
    # oftype, not a type T = typeof(hw) captured by the generator: a captured type is a DataType field of the closure
    # log(s) once per segment, not at every node (#78)
    log_s = log(s)
    return sum(oftype(hw, BRIDGE_WEIGHTS[j]) * hw * bridge_integrand(@muladd(c + hw * oftype(hw, BRIDGE_NODES[j])), m, s, log_s, h) for j in eachindex(BRIDGE_NODES))
end
function bridge_integrand(z, m, s, log_s, h)
    x = @muladd innermost_value(m) + innermost_value(s) * z
    return exp(log_density_default(z)) * h(x) * v_mod(log_density(x, m, s, log_s))
end

# Value at the previous date of a path that, at the exercise date (bridge mean m, standard deviation s), is exercised
# in region (discounted payoff) and otherwise continues with value W.
# The integrands of the bridge as callable structs: payout_number dispatches on them.
struct PayoffAt{O}
    option::O
end
(p::PayoffAt)(x) = payout_f(x, p.option)
struct UnitPayoff end
(::UnitPayoff)(x) = 1
payout_number(s, ::UnitPayoff) = one(s)
segments_integral(segments, m, s, h) = sum(segment -> lrm_segment(segment[1], segment[2], m, s, h), segments)

function bridge_vibrato(W, m, s, region, am_opt, discount)
    mv = innermost_value(m)
    sv = innermost_value(s)
    Z = convert(typeof(mv), BRIDGE_Z)
    exercise = Tuple{typeof(mv), typeof(mv)}[]
    for (lo, hi) in region
        a = max((lo - mv) / sv, -Z)
        b = min((hi - mv) / sv, Z)
        a < b && push!(exercise, (a, b))
    end
    # All the bridge mass in the continuation region.
    isempty(exercise) && return W
    payoff_integral = segments_integral(exercise, m, s, PayoffAt(am_opt))
    continuation = Tuple{typeof(mv), typeof(mv)}[]
    a = -Z
    for (lo, hi) in exercise
        lo > a && push!(continuation, (a, lo))
        a = hi
    end
    a < Z && push!(continuation, (a, Z))
    stay = isempty(continuation) ? zero(payoff_integral) : segments_integral(continuation, m, s, UnitPayoff())
    return @muladd discount * payoff_integral + W * stay
end

# One exercise date for all the paths: on the host by moments, or bridge_vibrato path by path when the order of the
# derivatives is unknown (path_blocks.jl).
bridge_step(W, m, s, region, am_opt, discount, mcBaseData) = host_bridge(W, m, s, region, am_opt, discount, moment_count(promote_type(eltype(m), typeof(s))))
host_bridge(W, m, s, region, am_opt, discount, ::Nothing) = bridge_vibrato.(W, m, s, Ref(region), Ref(am_opt), discount)
# the floats of Mooncake and Enzyme: the moments are a constant, as in table_paths
host_bridge(W, m::AbstractVector{<:AbstractFloat}, s::AbstractFloat, region, am_opt, discount, ::Nothing) = table_bridge(W, m, s, region, am_opt, discount, Val(2 * FLOAT_ORDER + 1))
# The value of a path at the previous date is discount Σ_k c_k P_k + W (1 - Σ_k c_k E_k), with c_k the coefficients of its
# density weight, P_k and E_k the moments of the payoff and of 1 over the exercise region: the density integrates to one, so
# the continuation region needs no nodes. Only the paths that can reach the region are integrated, the others keep W.
function host_bridge(W, m, s, region, am_opt, discount, count::Val)
    values = copy(W)
    terms = sigma_terms(s)
    foreach_bridge_block(m, s, region, am_opt, count) do payoff, one_, paths
        @inbounds for (j, i) in enumerate(paths)
            c = score_coefficients(m[i], terms, count)
            values[i] = @muladd discount * moment_sum(c, payoff.moments, j) + W[i] * (1 - moment_sum(c, one_.moments, j))
        end
    end
    return values
end
# f(payoff, one_, paths) of every block of the paths that reach the region, with the moments of the payoff and of 1: values only
function foreach_bridge_block(f::F, m, s, region, am_opt, count) where {F}
    v_m, v_s = innermost_value.(m), innermost_value(s)
    Z = convert(eltype(v_m), BRIDGE_Z)
    reached = findall(x -> any(((lo, hi),) -> max((lo - x) / v_s, -Z) < min((hi - x) / v_s, Z), region), v_m)
    rule = (convert(Vector{eltype(v_m)}, BRIDGE_NODES), convert(Vector{eltype(v_m)}, BRIDGE_WEIGHTS))
    for paths in Iterators.partition(reached, PATH_BLOCK)
        block = BlockBuffers{eltype(v_m)}(v_m[paths], v_s)
        payoff, one_ = BlockMoments{eltype(v_m)}(count, length(paths)), BlockMoments{eltype(v_m)}(count, length(paths))
        start_moments!(payoff)
        start_moments!(one_)
        for (lo, hi) in region
            @. block.lower = clamp((lo - block.mu) / v_s, -Z, Z)
            @. block.upper = clamp((hi - block.mu) / v_s, -Z, Z)
            add_bridge_piece!(payoff, one_, am_opt, block, rule)
        end
        f(payoff, one_, paths)
    end
    return nothing
end
# paths × (payoff, 1) × moments, zero on the paths that do not reach the region
bridge_table(m, s, region, am_opt, count) = natively(fill_bridge_table, m, s, region, am_opt, count)
function fill_bridge_table(m, s, region, am_opt, count::Val{K}) where {K}
    table = zeros(promote_type(eltype(m), typeof(s)), length(m), 2, K)
    foreach_bridge_block(m, s, region, am_opt, count) do payoff, one_, paths
        store_moments!(table, payoff, paths, 1, 0)
        store_moments!(table, one_, paths, 2, 0)
    end
    return table
end
function table_bridge(W, m, s, region, am_opt, discount, count)
    table = bridge_table(m, s, region, am_opt, count)
    values = Vector{promote_type(eltype(W), eltype(m), typeof(s), typeof(discount))}(undef, length(W))
    terms = sigma_terms(s)
    @inbounds for i in eachindex(values)
        # the mass over the region: zero on a path that does not reach it, which keeps W
        if iszero(table[i, 2, 1])
            values[i] = W[i]
        else
            c = score_coefficients(m[i], terms, count)
            values[i] = @muladd discount * table_sum(c, table, i, 1, 1) + W[i] * (1 - table_sum(c, table, i, 2, 1))
        end
    end
    return values
end
function add_bridge_piece!(payoff, one_, am_opt, block, (x, w))
    for i in eachindex(x, w)
        legendre_node!(block, x[i], w[i])
        add_node!(payoff, block.z, block.w, block.price, am_opt, length(block.mu))
        add_node!(one_, block.z, block.w, block.price, UnitPayoff(), length(block.mu))
    end
    return nothing
end
# On the GPU: the exercise region is the same for every path, so its pieces are the same in number on every path (each
# interval of the region, clamped to ±BRIDGE_Z in standard deviations of the path, and the gaps between them); an empty
# piece has zero width and adds zero, as in device_option_paths. Each piece is one broadcast of paths × nodes.
function bridge_step(W, m, s, region, am_opt, discount, mcBaseData::CudaConfig)
    isempty(region) && return W
    x_row = node_row(m, BRIDGE_NODES)
    w_row = node_row(m, BRIDGE_WEIGHTS)
    mv = innermost_value.(m)
    sv = innermost_value(s)
    Z = convert(eltype(mv), BRIDGE_Z)
    cut(y) = @. clamp((y - mv) / sv, -Z, Z)
    starts = [cut(lo) for (lo, _) in region]
    ends = [cut(hi) for (_, hi) in region]
    segment(za, zb, h) = device_bridge_segment(za, zb, m, s, h, x_row, w_row)
    payoff_integral = sum(segment(za, zb, PayoffAt(am_opt)) for (za, zb) in zip(starts, ends))
    # the continuation region: the gaps [-Z, a_1], [b_1, a_2], ..., [b_n, Z]
    lower = fill!(similar(mv), -Z)
    upper = fill!(similar(mv), Z)
    stay = sum(segment(za, zb, UnitPayoff()) for (za, zb) in zip([[lower]; ends], [starts; [upper]]))
    # a path whose bridge mass is all in the continuation region keeps W, as in bridge_vibrato
    exercised = reduce((e, (za, zb)) -> e .| (za .< zb), zip(starts, ends); init = false)
    return @. bridge_value(exercised, W, payoff_integral, stay, discount)
end
device_bridge_segment(za, zb, m, s, h, x_row, w_row) = (h_ref = Ref(h); log_s = log(s); sum_nodes(@muladd @. w_row * (zb - za) / 2 * bridge_integrand((za + zb) / 2 + (zb - za) / 2 * x_row, m, s, log_s, h_ref)))
function bridge_value(exercised, W, payoff_integral, stay, discount)
    value = @muladd discount * payoff_integral + W * stay
    return ifelse(exercised, value, oftype(value, W))
end
