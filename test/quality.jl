# Aqua.jl (ambiguities, piracy, unbound type parameters, stale dependencies, compat entries) and type stability: every
# pricer is inferred (a filtered generator in a sum, or a vector splatted into a tuple, is not).
using Aqua
@testset "Aqua" begin
    Aqua.test_all(VibratoMonteCarlo)
end

@testset "Inferred pricers" begin
    rfCurve = ZeroRate(0.02)
    und = Underlying(100.0, 0.01)
    opt = EuropeanOption(1.0, 105.0)
    smile = FinancialMonteCarlo.EuropeanOptionSmile(1.0, [95.0, 105.0], [true, false])
    anti = FinancialMonteCarlo.AntitheticMC()
    mc(n, s; sampling = anti) = MonteCarloConfiguration(n, s; sampling = sampling)
    gl, analytic = VibratoMonteCarloGaussLegendre(), VibratoMonteCarloAnalytic()
    cases = [("Vibrato, Black Scholes", (BlackScholesProcess(0.2), und), Vibrato(mc(200, 4), gl), opt), ("Vibrato, Black Scholes, smile", (BlackScholesProcess(0.2), und), Vibrato(mc(200, 4), gl), smile), ("Vibrato, Black Scholes, stratified MC inner", (BlackScholesProcess(0.2), und), Vibrato(mc(200, 4), VibratoMonteCarlo.VibratoMonteCarloStratified(32)), opt), ("Vibrato, Black Scholes, stratified MC inner, smile", (BlackScholesProcess(0.2), und), Vibrato(mc(200, 4), VibratoMonteCarlo.VibratoMonteCarloStratified(32)), smile), ("Vibrato, Black Scholes, MC inner", (BlackScholesProcess(0.2), und), Vibrato(mc(200, 4; sampling = FinancialMonteCarlo.SobolMC()), VibratoMonteCarloStandard(32)), opt), ("Vibrato, Heston", heston(0.2, 100.0, 0.01), Vibrato(mc(200, 4), gl), opt), ("Vibrato, FFT density", variance_gamma(0.2, 100.0, 0.01), Vibrato(mc(200, 2), analytic), opt), ("VibratoSaltando, Kou", kou(0.2, 100.0, 0.01), VibratoSaltando(mc(200, 4), gl), opt), ("VibratoSaltando, Merton, smile", merton(0.2, 100.0, 0.01), VibratoSaltando(mc(200, 4), gl), smile), ("VibratoSaltando, VG", variance_gamma(0.2, 100.0, 0.01), VibratoSaltando(mc(200, 4), gl), opt), ("PureLRM, FFT density", kou(0.2, 100.0, 0.01), PureLRM(mc(200, 2), analytic), opt), ("PureLRM, Heston", heston(0.2, 100.0, 0.01), PureLRM(mc(200, 2), analytic), opt), ("Vibrato, American", (BlackScholesProcess(0.2), und), Vibrato(mc(200, 4), gl), AmericanOption(1.0, 105.0, false)), ("Vibrato, FFT density, smile", variance_gamma(0.2, 100.0, 0.01), Vibrato(mc(200, 2), analytic), smile), ("Vibrato, FFT density, Kou, smile", kou(0.2, 100.0, 0.01), Vibrato(mc(200, 2), analytic), smile), ("PureLRM, Heston, smile", heston(0.2, 100.0, 0.01), PureLRM(mc(200, 2), analytic), smile)]
    @testset "$name" for (name, model, method, payoff) in cases
        @test (@inferred pricer(model..., rfCurve, method, payoff)) isa Union{Float64, Vector{Float64}}
    end
end

# The mode of a Vibrato method is the one of its configuration (FinancialMonteCarlo 0.6); the batched modes are refused.
@testset "Execution mode" begin
    mc = MonteCarloConfiguration(200, 4; seed = 3)
    gl = VibratoMonteCarloGaussLegendre()
    for method in (Vibrato(mc, gl), VibratoSaltando(mc, gl), PureLRM(mc, gl), VibratoMonteCarlo.Conditional(mc), VibratoMonteCarlo.ConditionalSaltando(mc))
        @test FinancialMonteCarlo.execution_mode(method) == FinancialMonteCarlo.SerialMode()
        moved = FinancialMonteCarlo.with_mode(method, FinancialMonteCarlo.SerialMode())
        @test typeof(moved) == typeof(method) && moved.mc.Nsim == 200 && moved.mc.rng.seed == 3
    end
    @test_throws ArgumentError Vibrato(MonteCarloConfiguration(200, 4; mode = FinancialMonteCarlo.MultiThreading()), gl)
    @test_throws ArgumentError VibratoMonteCarlo.Conditional(MonteCarloConfiguration(200, 4; mode = FinancialMonteCarlo.MultiThreading()))
end

# Invalid inputs throw explicit exceptions, not AssertionError (#58): a misconfigured method fails in its constructor with
# ArgumentError, a maturity out of its domain with DomainError.
@testset "Input validation" begin
    @test_throws ArgumentError VibratoMonteCarloStandard(0)
    @test_throws ArgumentError VibratoMonteCarloAnalytic(0)
    @test_throws ArgumentError VibratoMonteCarloAnalytic(100, 3.0, -3.0)
    @test_throws ArgumentError VibratoMonteCarlo.VibratoMonteCarloGaussHermite(-1)
    @test_throws ArgumentError VibratoMonteCarloGaussLegendre(0)
    # neither a Gaussian last step in log S nor a Lévy process, no FinancialFFT exponent: a clear error, not the FieldError of σ
    # or the MethodError of the Lévy drift (#99)
    for model in (BachelierProcess(20.0), LogNormalMixture((0.2, 0.3), (0.6,)), ShiftedProcess(KouProcess(0.2, 5.0, 0.3, 30.0, 20.0), 0.1)), method in (Vibrato(MonteCarloConfiguration(10, 2), VibratoMonteCarloGaussLegendre()), PureLRM(MonteCarloConfiguration(10, 2), VibratoMonteCarloGaussLegendre()))
        @test_throws ArgumentError pricer(model, Underlying(100.0, 0.01), ZeroRate(0.02), method, EuropeanOption(1.0, 100.0))
    end
    @test_throws ArgumentError pricer(BachelierProcess(20.0), Underlying(100.0, 0.01), ZeroRate(0.02), Vibrato(MonteCarloConfiguration(10, 2), VibratoMonteCarloGaussLegendre()), AmericanOption(1.0, 100.0))
    model = HestonProcess(0.2, 0.2, 0.0, 0.2, 0.2, 0.2)
    # the FFT density takes one inner rule: a clear error before the paths, not a MethodError after them (#83)
    fft_cases = [(KouProcess(0.2, 5.0, 0.3, 30.0, 20.0), Vibrato, EuropeanOption(1.0, 100.0)), (KouProcess(0.2, 5.0, 0.3, 30.0, 20.0), PureLRM, EuropeanOption(1.0, 100.0)), (model, PureLRM, EuropeanOption(1.0, 100.0)), (KouProcess(0.2, 5.0, 0.3, 30.0, 20.0), Vibrato, AmericanOption(1.0, 100.0))]
    for (process, method, option) in fft_cases, rule in (VibratoMonteCarloGaussLegendre(), VibratoMonteCarloStandard(16), VibratoMonteCarlo.VibratoMonteCarloGaussHermite(16), VibratoMonteCarlo.VibratoMonteCarloStratified(16))
        @test_throws "VibratoMonteCarloAnalytic" pricer(process, Underlying(100.0, 0.01), ZeroRate(0.02), method(MonteCarloConfiguration(10, 2), rule), option)
        @test_throws ArgumentError pricer(process, Underlying(100.0, 0.01), ZeroRate(0.02), method(MonteCarloConfiguration(10, 2), rule), option)
    end
    # one time step: no path before the last step to simulate
    for mc in (MonteCarloConfiguration(10, 1), MonteCarloConfiguration(10, 1; sampling = FinancialMonteCarlo.AntitheticMC()), MonteCarloConfiguration(10, 1; sampling = FinancialMonteCarlo.SobolMC()))
        @test_throws DomainError pricer(model, Underlying(100.0, 0.0), ZeroRate(0.01), Vibrato(mc, VibratoMonteCarloGaussLegendre()), EuropeanOption(1.0, 100.0))
    end
end

# A Float32 model gives a Float32 price (#45): the inner samples, nodes and grids take the type of the paths.
@testset "Float32" begin
    und = Underlying(100.0f0, 0.0f0)
    rf32 = ZeroRate(0.01f0)
    opt32 = EuropeanOption(1.0f0, 100.0f0)
    bs = BlackScholesProcess(0.2f0)
    mc = MonteCarloConfiguration(200, 4)
    anti = MonteCarloConfiguration(200, 4; sampling = FinancialMonteCarlo.AntitheticMC())
    sobol = MonteCarloConfiguration(200, 4; sampling = FinancialMonteCarlo.SobolMC())
    cases = [("Black Scholes, MC inner", bs, Vibrato(mc, VibratoMonteCarloStandard(32))), ("Black Scholes, antithetic MC inner", bs, Vibrato(anti, VibratoMonteCarloStandard(32))), ("Black Scholes, Sobol MC inner", bs, Vibrato(sobol, VibratoMonteCarloStandard(32))), ("Black Scholes, stratified MC inner", bs, Vibrato(mc, VibratoMonteCarlo.VibratoMonteCarloStratified(32))), ("Black Scholes, Gauss-Legendre", bs, Vibrato(mc, VibratoMonteCarloGaussLegendre())), ("Black Scholes, Gauss-Hermite", bs, Vibrato(mc, VibratoMonteCarlo.VibratoMonteCarloGaussHermite(64))), ("Black Scholes, Analytic", bs, Vibrato(mc, VibratoMonteCarloAnalytic())), ("Heston, antithetic", HestonProcess(0.2f0, 0.2f0, 0.0f0, 0.2f0, 0.2f0, 0.2f0), Vibrato(anti, VibratoMonteCarloGaussLegendre())), ("Kou, VibratoSaltando", KouProcess(0.2f0, 3.0f0, 0.4f0, 10.0f0, 5.0f0), VibratoSaltando(mc, VibratoMonteCarloGaussLegendre())), ("VG, FFT density", VarianceGammaProcess(0.2f0, -0.1f0, 0.2f0), Vibrato(mc, VibratoMonteCarloAnalytic())), ("PureLRM, Black Scholes", bs, PureLRM(mc, VibratoMonteCarloGaussLegendre()))]
    @testset "$name" for (name, model, method) in cases
        @test pricer(model, und, rf32, method, opt32) isa Float32
    end
    # VibratoSaltando on VG and NIG: G_T drawn in the type of the law, with every sampling (#89)
    @testset "$(nameof(typeof(model))), VibratoSaltando, $(nameof(typeof(cfg.sampling)))" for model in (VarianceGammaProcess(0.2f0, -0.1f0, 0.2f0), NormalInverseGaussianProcess(0.2f0, -0.1f0, 0.2f0)), cfg in (mc, anti, sobol)
        @test pricer(model, und, rf32, VibratoSaltando(cfg, VibratoMonteCarloGaussLegendre()), opt32) isa Float32
    end
    # American options: the bridge bounds and nodes in the type of the paths (#67)
    @testset "American, $name" for (name, model, method) in (("Black Scholes", bs, Vibrato(mc, VibratoMonteCarloGaussLegendre())), ("VG, FFT density", VarianceGammaProcess(0.2f0, -0.1f0, 0.2f0), Vibrato(mc, VibratoMonteCarloAnalytic())))
        @test pricer(model, und, rf32, method, AmericanOption(1.0f0, 105.0f0, false)) isa Float32
    end
    # the log density of G_T, which weights the derivatives over κ and T of VG and NIG (#70)
    @testset "derivatives over κ and T, $(nameof(Model))" for Model in (VarianceGammaProcess, NormalInverseGaussianProcess)
        price(κ, T) = pricer(Model(0.2f0, -0.1f0, κ), und, rf32, VibratoMonteCarlo.ConditionalSaltando(mc), EuropeanOption(T, 105.0f0))
        @test ForwardDiff.derivative(κ -> price(κ, 1.0f0), 0.2f0) isa Float32
        @test ForwardDiff.derivative(T -> price(0.2f0, T), 1.0f0) isa Float32
    end
end
