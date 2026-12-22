@isdefined(TEST_UTILS_LOADED) || include("utils.jl")

# All the strikes of a smile share the paths, so on the same seed every entry equals the option priced alone.
@testset "Smiles" begin
    T, S0, d, r, σ = 1.0, 100.0, 0.01, 0.02, 0.2
    und = Underlying(S0, d)
    K, isCall = [90.0, 100.0, 115.0], [true, false, true]
    rfCurve = ZeroRate(r)
    eu_smile = FinancialMonteCarlo.EuropeanOptionSmile(T, K, isCall)
    bin_smile = FinancialMonteCarlo.BinaryEuropeanOptionSmile(T, K, isCall)
    eu_opts = EuropeanOption.(T, K, isCall)
    bin_opts = BinaryEuropeanOption.(T, K, isCall)
    gl = VibratoMonteCarloGaussLegendre()
    analytic = VibratoMonteCarloAnalytic()
    mc = MonteCarloConfiguration(500, 4)
    bs = BlackScholesProcess(σ)

    cases = (("vibrato, Black-Scholes", opt -> pricer(bs, und, rfCurve, Vibrato(mc, gl), opt)), ("vibrato, FFT density", opt -> pricer(variance_gamma(σ, S0, d)..., rfCurve, Vibrato(MonteCarloConfiguration(200, 2), analytic), opt)), ("VibratoSaltando, finite activity", opt -> pricer(kou(σ, S0, d)..., rfCurve, VibratoSaltando(mc, gl), opt)), ("VibratoSaltando, infinite activity", opt -> pricer(variance_gamma(σ, S0, d)..., rfCurve, VibratoSaltando(mc, gl), opt)), ("PureLRM, Black-Scholes", opt -> pricer(bs, und, rfCurve, PureLRM(mc, gl), opt)), ("PureLRM, FFT density", opt -> pricer(variance_gamma(σ, S0, d)..., rfCurve, PureLRM(mc, analytic), opt)),
        # the inner integrations on shared nodes of a Gaussian step (#87): analytic, Gauss-Hermite, MC (and antithetic) samples
        ("vibrato, Black-Scholes, analytic", opt -> pricer(bs, und, rfCurve, Vibrato(mc, analytic), opt)),
        ("vibrato, Black-Scholes, Gauss-Hermite", opt -> pricer(bs, und, rfCurve, Vibrato(mc, VibratoMonteCarlo.VibratoMonteCarloGaussHermite(64)), opt)),
        ("vibrato, Black-Scholes, MC inner", opt -> pricer(bs, und, rfCurve, Vibrato(mc, VibratoMonteCarloStandard(32)), opt)),
        ("vibrato, Black-Scholes, antithetic MC inner", opt -> pricer(bs, und, rfCurve, Vibrato(MonteCarloConfiguration(500, 4; sampling = FinancialMonteCarlo.AntitheticMC()), VibratoMonteCarloStandard(32)), opt)))
    @testset "$name" for (name, price) in cases
        for (smile, opts) in ((eu_smile, eu_opts), (bin_smile, bin_opts))
            @test price(smile) ≈ price.(opts) rtol = 1e-8
        end
    end

    # with derivatives the FFT density of a path is tabulated once for the smile (#74, #79)
    @testset "derivatives, FFT density" begin
        vega(opt) = ForwardDiff.derivative(x -> pricer(kou(x, S0, d)..., rfCurve, Vibrato(MonteCarloConfiguration(200, 2), analytic), opt), σ)
        @test vega(eu_smile) ≈ vega.(eu_opts) rtol = 1e-8
    end

    @testset "against the closed form, with derivatives" begin
        @test pricer(bs, und, rfCurve, PureLRM(mc, gl), bin_smile) ≈ blsbin.(S0, K, r, T, σ, d, isCall) rtol = 1e-9
        delta_smile = ForwardDiff.derivative(x -> pricer(BlackScholesProcess(σ), Underlying(x, d), rfCurve, PureLRM(mc, gl), eu_smile), S0)
        @test delta_smile ≈ ForwardDiff.derivative(x -> blsprice.(x, K, r, T, σ, d, isCall), S0) rtol = 1e-8
    end
end
