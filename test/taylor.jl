@isdefined(TEST_UTILS_LOADED) || include("utils.jl")

@testset "TaylorSeries, Gauss-Hermite integration" begin
    S0_v = 100.0
    S0 = taylor_expand(identity, S0_v, order = 5)
    S0_h = hyper(S0_v, 1.0, 1.0, 0.0)
    K = 105.0
    r = 0.02
    T = 1.0
    d = 0.0
    und = Underlying(S0, d)
    σ = 0.2
    rfCurve = ZeroRate(r)
    eu_opt = EuropeanOption(T, K)
    vb_mc = VibratoMonteCarlo.VibratoMonteCarloGaussHermite()

    @testset "Black Scholes" begin
        # Errors observed over 8 seeds ≤ 1.6e-2 (value), 1.4e-2 (gamma).
        mc = MonteCarloConfiguration(40_000, 30)
        bs_model = BlackScholesProcess(σ)
        ref = blsprice(S0_h, K, r, T, σ, d)
        @testset "vibrato" begin
            test_value_and_derivatives(pricer(bs_model, und, rfCurve, Vibrato(mc, vb_mc), eu_opt), ref; rtol = 3e-2)
        end
        @testset "PureLRM" begin
            test_value_and_derivatives(pricer(bs_model, und, rfCurve, PureLRM(mc, vb_mc), eu_opt), ref; rtol = 1e-2)
        end
    end

    @testset "Kou, vibrato saltando" begin
        # Errors observed over 8 seeds ≤ 2.3e-2 (value), 1.3e-2 (delta), 5.1e-2 (gamma).
        mc = MonteCarloConfiguration(40_000, 300; sampling = FinancialMonteCarlo.AntitheticMC())
        res = pricer(kou(σ, S0, d; λ = 50.0)..., rfCurve, VibratoSaltando(mc, VibratoMonteCarlo.VibratoMonteCarloGaussHermite(200)), eu_opt)
        ref = pricer(kou(σ, S0_h, d; λ = 50.0)..., rfCurve, LewisMethod(600.0, 20000), eu_opt)
        test_value_and_derivatives(res, ref; rtol = 4e-2, rtol_second = 1e-1)
    end

    # TaylorSeries has no eps: the floors of the Heston variance and of the FFT density go through eps_value.
    # On the same paths the derivatives are exact, but for the second derivatives of a Heston call or put, European or American:
    # hyper duals take the payoff moments and TaylorSeries the nodes one by one, and on the paths whose variance is at its floor
    # (0 to 7 of 500) the rounding of the payoff is divided by that variance. Both are up to 1e-3 off a BigFloat sum on the same
    # paths, 1e-15 without these paths (20 seeds). A binary, 0 or 1, has no such rounding, and with a small volatility of
    # variance no path reaches the floor: these are compared strictly.
    calm_heston(σ_v, S0, d) = (HestonProcess(σ_v, 0.2, 0.0, 2.0, 0.2, 0.04), Underlying(S0, d))
    σ_calm = 0.05
    @testset "same as hyper duals" begin
        analytic = VibratoMonteCarloAnalytic()
        am_opt = AmericanOption(T, K, false)
        bin_opt = BinaryEuropeanOption(T, K)
        plain, antithetic = FinancialMonteCarlo.StandardMC(), FinancialMonteCarlo.AntitheticMC()
        heston_price(model, σ_v, sampling, opt) = x -> pricer(model(σ_v, x, d)..., rfCurve, Vibrato(MonteCarloConfiguration(500, 4; sampling = sampling), vb_mc), opt)
        kou_price(method, opt, Nstep) = x -> pricer(kou(σ, x, d)..., rfCurve, method(MonteCarloConfiguration(200, Nstep), analytic), opt)
        cases = Any[("vibrato, FFT density", kou_price(Vibrato, eu_opt, 2), 1e-9), ("PureLRM, FFT density", kou_price(PureLRM, eu_opt, 2), 1e-9), ("Vibrato (American), FFT density", kou_price(Vibrato, am_opt, 4), 1e-9)]
        for (name, sampling, opt) in (("vibrato, Heston", plain, eu_opt), ("vibrato, Heston, antithetic", antithetic, eu_opt), ("Vibrato (American), Heston", plain, am_opt))
            push!(cases, (name, heston_price(heston, σ, sampling, opt), 2e-3), ("$name, no path at the floor", heston_price(calm_heston, σ_calm, sampling, opt), 1e-9))
        end
        push!(cases, ("vibrato, Heston, binary", heston_price(heston, σ, plain, bin_opt), 1e-9), ("vibrato, Heston, antithetic, binary", heston_price(heston, σ, antithetic, bin_opt), 1e-9))
        @testset "$name" for (name, price, rtol_second) in cases
            test_value_and_derivatives(price(taylor_expand(identity, S0_v, order = 2)), price(S0_h); rtol = 1e-9, rtol_second = rtol_second)
        end
    end

    @testset "TaylorN against ForwardDiff, Heston" begin
        mc = MonteCarloConfiguration(500, 4)
        # the call with the first model: the rounding of the paths at the floor, as above
        @testset "$name" for (name, model, σ_v, opt, rtol, rtol_second) in (("binary", heston, σ, BinaryEuropeanOption(T, K), 1e-10, 1e-9), ("call", heston, σ, eu_opt, 1e-8, 2e-3), ("call, no path at the floor", calm_heston, σ_calm, eu_opt, 1e-10, 1e-9))
            x0 = [S0_v, σ_v]
            price(x) = pricer(model(x[2], x[1], d)..., rfCurve, Vibrato(mc, vb_mc), opt)
            res = price(taylor_expand(x -> x, x0; order = 2))
            @test [res[1][1], res[1][2]] ≈ ForwardDiff.gradient(price, x0) rtol = rtol
            @test [2*res[2][1] res[2][2]; res[2][2] 2*res[2][3]] ≈ ForwardDiff.hessian(price, x0) rtol = rtol_second
        end
    end

    # FinancialFFT ≥ 0.2.1 transforms TaylorN and nested ForwardDiff duals. Hessian entries observed ≤ 8e-11 relative to hyper duals.
    @testset "TaylorN and ForwardDiff.hessian, FFT density" begin
        analytic = VibratoMonteCarloAnalytic()
        x0 = [S0_v, σ]
        cases = (("vibrato", x -> pricer(kou(x[2], x[1], d)..., rfCurve, Vibrato(MonteCarloConfiguration(200, 2), analytic), eu_opt)), ("PureLRM", x -> pricer(kou(x[2], x[1], d)..., rfCurve, PureLRM(MonteCarloConfiguration(200, 2), analytic), eu_opt)))
        @testset "$name" for (name, price) in cases
            # Hyper duals along the directions i and j give the entry (i, j) of the Hessian.
            direction(i, j) = [hyper(x0[k], Float64(k == i), Float64(k == j), 0.0) for k in eachindex(x0)]
            grad = [price(direction(i, i)).epsilon1 for i in eachindex(x0)]
            hess = [price(direction(i, j)).epsilon12 for i in eachindex(x0), j in eachindex(x0)]
            res = price(taylor_expand(x -> x, x0; order = 2))
            @test [res[1][1], res[1][2]] ≈ grad rtol = 1e-10
            @test [2*res[2][1] res[2][2]; res[2][2] 2*res[2][3]] ≈ hess rtol = 1e-9
            @test ForwardDiff.gradient(price, x0) ≈ grad rtol = 1e-10
            @test ForwardDiff.hessian(price, x0) ≈ hess rtol = 1e-9
        end
    end
end
