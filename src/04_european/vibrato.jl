struct LRMInterfaceArguments{num_1, num_2}
    Z::num_1
    option::num_2
    function LRMInterfaceArguments(a::num_1, b::num_2) where {num_1, num_2}
        return new{num_1, num_2}(a, b)
    end
end

Base.broadcastable(x::LRMInterfaceArguments) = Ref(x)

# A smile with an inner rule on fixed nodes: one integral per option, on the same nodes. The integrand of a whole smile
# builds its options and two vectors at every node (a vector per node and path). Gauss-Legendre splits each option at its
# own strike (#42), so its nodes differ per strike: one integration per option. The trapezoid rule and Gauss-Hermite
# share the nodes: the terms of the nodes once per path, then the payoff of each strike (smile_node_sums, #87). Not
# VibratoMonteCarloStandard, which draws new samples at every call: it draws them once per path and integrates the options
# of the smile on them in lrm.jl (#74, #87).
function lrm_interface_vec!(mu, sigma, received_args::LRMInterfaceArguments{<:Any, <:FinancialMonteCarlo.AbstractSmile}, mcBaseData, vb_mc::VibratoMonteCarloGaussLegendre)
    return map_strikes(strike -> lrm_interface_vec!(mu, sigma, LRMInterfaceArguments(received_args.Z, strike), mcBaseData, vb_mc), received_args.option)
end
function lrm_interface_vec!(mu, sigma, received_args::LRMInterfaceArguments{<:Any, <:FinancialMonteCarlo.AbstractSmile}, mcBaseData, ::VibratoMonteCarloAnalytic)
    z, w = received_args.Z
    prices, weights = smile_node_terms(node_points(z, mu, sigma), mu, sigma, log(sigma))
    return smile_node_sums(prices, weights, w, mu, received_args.option)
end
# as the option: Σ integrand(x √2) w / √π
function lrm_interface_vec!(mu, sigma, received_args::LRMInterfaceArguments{<:Any, <:FinancialMonteCarlo.AbstractSmile}, mcBaseData, ::VibratoMonteCarloGaussHermite)
    x, w = received_args.Z
    prices, weights = smile_node_terms(node_points(map(x_j -> x_j * sqrt2, x), mu, sigma), mu, sigma, log(sigma))
    return smile_node_sums(prices, weights, w, mu, received_args.option) ./ sqrtπ
end
# the samples of the path once for the smile (#103), each pair with its weight, as inner_mean on antithetic pairs
function lrm_interface_vec!(mu, sigma, received_args::LRMInterfaceArguments{<:Any, <:FinancialMonteCarlo.AbstractSmile}, mcBaseData, ::VibratoMonteCarloStratified)
    z, w = stratified_samples!(received_args.Z, mcBaseData)
    log_sigma = log(sigma)
    prices_p, weights_p = smile_node_terms(node_points(z, mu, sigma), mu, sigma, log_sigma)
    prices_m, weights_m = smile_node_terms(node_points(map(-, z), mu, sigma), mu, sigma, log_sigma)
    v_mu = innermost_value(mu)
    return map_strikes(received_args.option) do strike
        baseline = payout_f(v_mu, strike)
        return sum(i -> w[i] * (smile_term(prices_p[i], weights_p[i], strike, baseline) + smile_term(prices_m[i], weights_m[i], strike, baseline)), eachindex(z, w))
    end
end

# The methods that average over simulated paths. reduce_paths(reduction, mcProcess, und, rfCurve, method, option) calls
# reduction with the price of each path given what the method conditions on, the weight of the path (true: none) and, when
# the values are not discounted yet, their discount: path_price for the price, discounted_samples for its error estimate
# (error_estimates.jl, #76). A function to call, not values to return: Enzyme's Hessians fail on a returned tuple of an
# array and floats.
const PathMethod = Union{Vibrato, VibratoSaltando, Conditional, ConditionalSaltando}
pricer(mcProcess::FinancialMonteCarlo.BaseProcess, und::FinancialMonteCarlo.AbstractUnderlying, rfCurve::FinancialMonteCarlo.AbstractZeroRateCurve, method::PathMethod, eu_opt::EuropeanLike) = reduce_paths(path_price, mcProcess, und, rfCurve, method, eu_opt)
path_price(values, weight) = subordinator_mean(values, weight)
path_price(values, weight, discount) = subordinator_mean(values, weight) * discount

function reduce_paths(reduction::F, mcProcess::BlackScholesProcess, und::FinancialMonteCarlo.AbstractUnderlying, rfCurve::FinancialMonteCarlo.AbstractZeroRateCurve, method::Vibrato, eu_opt_::EuropeanLike) where {F}
    # the single options of a smile are built on the host, in every mode: its strikes come to the host first
    eu_opt = FinancialMonteCarlo.to_mode(eu_opt_, FinancialMonteCarlo.SerialMode())
    mcBaseData, vb_mc = method.mc, method.vb_mc
    seed_paths!(mcBaseData)
    r = rfCurve.r
    d = FinancialMonteCarlo.dividend(und)
    S0 = und.S0
    σ = mcProcess.σ
    T = get_unique_maturity(eu_opt)
    drift_rn = (r - d) - drift_correction(mcProcess)
    dt = T / mcBaseData.Nstep
    step_vibrato = dt
    X = drifted_brownian(σ, drift_rn, mcBaseData, T - step_vibrato)
    mu_jump = @views @. add_drift(X[:, end] + log(S0), $(Ref(drift_rn)), T - step_vibrato, T)
    sigma_jump = σ * sqrt(step_vibrato)
    Z = init_lrm_vec(vb_mc, mcBaseData, mu_jump)
    #We pack the arguments that could be vectors, but that we don't want to broadcast into a utility struct.
    args = LRMInterfaceArguments(Z, eu_opt)
    return reduction(lrm_paths(mu_jump, sigma_jump, args, mcBaseData, vb_mc), true, discount_factor(r, T))
end

function reduce_paths(reduction::F, mcProcess::BlackScholesProcess, und::FinancialMonteCarlo.AbstractUnderlying, rfCurve::FinancialMonteCarlo.AbstractZeroRateCurve, method::Conditional, eu_opt::Union{EuropeanOption, BinaryEuropeanOption}) where {F}
    mcBaseData = method.mc
    seed_paths!(mcBaseData)
    r = rfCurve.r
    d = FinancialMonteCarlo.dividend(und)
    σ = mcProcess.σ
    T = eu_opt.T
    T_jump = T - T / mcBaseData.Nstep
    S_jump = FinancialMonteCarlo.simulate(mcProcess, und, rfCurve, mcBaseData, T_jump)
    S_jump_T = @views S_jump[:, end]
    # the step from T_jump to T is Black-Scholes with the mean rates of the step (#68)
    r_step, d_step = mean_rate(r, T_jump, T), mean_rate(d, T_jump, T)
    price = closed_form(eu_opt)
    return reduction(price.(S_jump_T, eu_opt.K, r_step, T - T_jump, σ, d_step, eu_opt.isCall), true, discount_factor(r, T_jump))
end

# The other Itô processes (BachelierProcess, LogNormalMixture): their last step is not Gaussian in log S, and FinancialFFT
# has no characteristic exponent for them. The generic method this replaces read σ and the Lévy drift correction, so it
# failed on them with a FieldError or a MethodError (#99): a clear error instead.
reduce_paths(::Any, mcProcess::FinancialMonteCarlo.ItoProcess, und::FinancialMonteCarlo.AbstractUnderlying, rfCurve::FinancialMonteCarlo.AbstractZeroRateCurve, method::Vibrato, eu_opt_::EuropeanLike) = throw(unsupported_ito(mcProcess, method))
unsupported_ito(mcProcess, method) = ArgumentError("$(nameof(typeof(method))) supports, among the Itô processes, BlackScholesProcess and HestonProcess: $(nameof(typeof(mcProcess))) has neither a Gaussian last step in log S nor a characteristic exponent in FinancialFFT.")

function reduce_paths(reduction::F, mcProcess::FinancialMonteCarlo.HestonProcess, und::FinancialMonteCarlo.AbstractUnderlying, rfCurve::FinancialMonteCarlo.AbstractZeroRateCurve, method::Vibrato, eu_opt_::EuropeanLike) where {F}
    # the single options of a smile are built on the host, in every mode: its strikes come to the host first
    eu_opt = FinancialMonteCarlo.to_mode(eu_opt_, FinancialMonteCarlo.SerialMode())
    mcBaseData, vb_mc = method.mc, method.vb_mc
    seed_paths!(mcBaseData)
    r = rfCurve.r
    d = FinancialMonteCarlo.dividend(und)
    T = get_unique_maturity(eu_opt)
    dt = T / mcBaseData.Nstep
    drift_rn = constant_rate(r, "Vibrato on Heston") - constant_rate(d, "Vibrato on Heston")
    (vol, S) = simulate_with_last_vol(mcProcess, und, rfCurve, mcBaseData, T - dt)
    # if vol is too low, the method does not work.
    mu_jump = @views @. log(S[:, end]) + (drift_rn - vol / 2) * dt
    sigma_jump = @. sqrt(dt * vol)
    Z = init_lrm_vec(vb_mc, mcBaseData, mu_jump)
    args = LRMInterfaceArguments(Z, eu_opt)
    return reduction(lrm_paths(mu_jump, sigma_jump, args, mcBaseData, vb_mc), true, discount_factor(r, T))
end

function reduce_paths(reduction::F, mcProcess::FinancialMonteCarlo.BaseProcess, und::FinancialMonteCarlo.AbstractUnderlying, rfCurve::FinancialMonteCarlo.AbstractZeroRateCurve, method::Vibrato, eu_opt_::EuropeanLike) where {F}
    # the single options of a smile are built on the host, in every mode: its strikes come to the host first
    eu_opt = FinancialMonteCarlo.to_mode(eu_opt_, FinancialMonteCarlo.SerialMode())
    mcBaseData, vb_mc = method.mc, method.vb_mc
    seed_paths!(mcBaseData)
    check_fft_rule(vb_mc, mcProcess)
    r = rfCurve.r
    T = get_unique_maturity(eu_opt)
    dt = T / mcBaseData.Nstep
    step_vibrato = dt
    S = FinancialMonteCarlo.simulate(mcProcess, und, rfCurve, mcBaseData, T - step_vibrato)
    S_end = @views S[:, end]
    # on the device of the paths in CudaMode, the density and the integration too
    law = fft_step_law(mcProcess, und, step_zero_rate(rfCurve, und, T - step_vibrato, T), step_vibrato, mcBaseData.mode)
    return reduction(aug_paths(law, eu_opt, vb_mc, S_end, mcBaseData), true, discount_factor(r, T))
end
