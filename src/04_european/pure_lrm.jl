function pricer(mcProcess::BlackScholesProcess, und::FinancialMonteCarlo.AbstractUnderlying, rfCurve::FinancialMonteCarlo.AbstractZeroRateCurve, method::PureLRM, eu_opt_::EuropeanLike)
    # the single options of a smile are built on the host, in every mode: its strikes come to the host first
    eu_opt = FinancialMonteCarlo.to_mode(eu_opt_, FinancialMonteCarlo.SerialMode())
    mcBaseData, vb_mc = method.mc, method.vb_mc
    set_seed!(mcBaseData)
    r = rfCurve.r
    d = FinancialMonteCarlo.dividend(und)
    σ = mcProcess.σ
    T = get_unique_maturity(eu_opt)
    drift_rn = r - d - drift_correction(mcProcess)
    # one point, a scalar: integrated on the host, or broadcast against the nodes on the device in CudaMode (#84)
    mu = add_drift(log(und.S0), drift_rn, zero(T), T)
    Z = init_lrm_vec(vb_mc, mcBaseData, mu)
    sigma_jump = σ * sqrt(T)
    args = LRMInterfaceArguments(Z, eu_opt)
    result = point_value(mu, sigma_jump, args, mcBaseData, vb_mc) * discount_factor(r, T)
    return result
end

# The models of FinancialMonteCarlo without a characteristic exponent in FinancialFFT: a clear error (vibrato.jl, #99).
pricer(mcProcess::Union{BachelierProcess, LogNormalMixture, ShiftedProcess}, und::FinancialMonteCarlo.AbstractUnderlying, rfCurve::FinancialMonteCarlo.AbstractZeroRateCurve, method::PureLRM, ::EuropeanLike) = throw(unsupported_model(mcProcess, method))

# The FFT density of log(S_T / S0): Lévy processes, and Heston, whose marginal density at T is not Gaussian (FinancialFFT
# computes it from its characteristic function; the Gaussian method above needs σ and the drift correction of a Lévy
# exponent, which Heston has not).
function pricer(mcProcess::FinancialMonteCarlo.BaseProcess, und::FinancialMonteCarlo.AbstractUnderlying, rfCurve::FinancialMonteCarlo.AbstractZeroRateCurve, method::PureLRM, eu_opt_::EuropeanLike)
    # the single options of a smile are built on the host, in every mode: its strikes come to the host first
    eu_opt = FinancialMonteCarlo.to_mode(eu_opt_, FinancialMonteCarlo.SerialMode())
    mcBaseData, vb_mc = method.mc, method.vb_mc
    set_seed!(mcBaseData)
    check_fft_rule(vb_mc, mcProcess)
    r = rfCurve.r
    T = get_unique_maturity(eu_opt)
    # one point, the scalar S0: in CudaMode the density is computed and evaluated on the device (#84)
    law = fft_step_law(mcProcess, und, rfCurve, T, mcBaseData.mode)
    return aug_point(law, eu_opt, vb_mc, und.S0, mcBaseData) * discount_factor(r, T)
end
