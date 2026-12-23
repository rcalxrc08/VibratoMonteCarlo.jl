@isdefined(TEST_UTILS_LOADED) || include("utils.jl")

# ConditionalSaltando (and conditional for Black-Scholes) prices the last diffusion in closed form: it is the exact inner
# integration limit of VibratoSaltando (vibrato), on the same paths.
@testset "conditional saltando" begin
    rfCurve = ZeroRate(0.02)
    S0 = hyper(100.0, 1.0, 1.0, 0.0)
    mc = MonteCarloConfiguration(10_000, 50)
    vb_mc = VibratoMonteCarlo.VibratoMonteCarloGaussHermite(200)

    for (name, model) in (("Kou", kou(0.2, S0, 0.01)), ("Merton", merton(0.2, S0, 0.01)))
        @testset "$name, European" begin
            opt = EuropeanOption(1.0, 105.0)
            res = pricer(model..., rfCurve, VibratoMonteCarlo.ConditionalSaltando(mc), opt)
            # Differences observed over 8 seeds ≤ 1.4e-5 (value), 1.2e-5 (delta), 6e-5 (gamma), the Gauss-Hermite error.
            test_value_and_derivatives(res, pricer(model..., rfCurve, VibratoSaltando(mc, vb_mc), opt); rtol = 2e-4)
        end
        @testset "$name, binary" begin
            opt = BinaryEuropeanOption(1.0, 105.0)
            res = value_and_derivatives(pricer(model..., rfCurve, VibratoMonteCarlo.ConditionalSaltando(mc), opt))
            ref = value_and_derivatives(pricer(model..., rfCurve, VibratoSaltando(mc, vb_mc), opt))
            # Gauss-Hermite converges slowly on the discontinuous payoff: differences observed over 8 seeds ≤ 1e-3 (value),
            # 1.5e-3 (delta). The gamma is ≈ 1e-4 or less, so it is compared in absolute terms (≤ 6.7e-6 observed).
            @test rel_err(res[1], ref[1]) < 3e-3
            @test rel_err(res[2], ref[2]) < 3e-3
            @test abs(res[3] - ref[3]) < 2e-5
        end
    end

    # Split at the strike, Gauss-Legendre is exact: differences observed ≤ 4.4e-15.
    @testset "exact with Gauss-Legendre" begin
        gl = VibratoMonteCarloGaussLegendre(48)
        # calls and puts: the closed form took every option for a call up to 0.10.0
        for model in (kou(0.2, S0, 0.01), merton(0.2, S0, 0.01)), opt in (EuropeanOption(1.0, 105.0), BinaryEuropeanOption(1.0, 105.0), EuropeanOption(1.0, 105.0, false), BinaryEuropeanOption(1.0, 105.0, false))
            res = value_and_derivatives(pricer(model..., rfCurve, VibratoSaltando(mc, gl), opt))
            @test all(isapprox.(res, value_and_derivatives(pricer(model..., rfCurve, VibratoMonteCarlo.ConditionalSaltando(mc), opt)); atol = 1e-12))
        end
        bs_model = BlackScholesProcess(0.2)
        for opt in (EuropeanOption(1.0, 105.0), EuropeanOption(1.0, 105.0, false), BinaryEuropeanOption(1.0, 105.0, false))
            res = value_and_derivatives(pricer(bs_model, Underlying(S0, 0.01), rfCurve, Vibrato(mc, gl), opt))
            @test all(isapprox.(res, value_and_derivatives(pricer(bs_model, Underlying(S0, 0.01), rfCurve, VibratoMonteCarlo.Conditional(mc), opt)); atol = 1e-12))
        end
    end

    # The same G_T for both, also when κ or T carry derivatives. Differences observed ≤ 3.7e-14.
    @testset "Gauss-Legendre on Lévy models" begin
        gl = VibratoMonteCarloGaussLegendre(48)
        hyper_of(x) = hyper(x, 1.0, 1.0, 0.0)
        var_gamma(S0, κ) = (VarianceGammaProcess(0.2, -0.15, κ), Underlying(S0, 0.0))
        nig(S0, κ) = (NormalInverseGaussianProcess(0.2, -0.1, κ), Underlying(S0, 0.0))
        for model in (var_gamma, nig), Option in (EuropeanOption, BinaryEuropeanOption)
            for (process, opt) in ((model(hyper_of(100.0), 0.2), Option(1.0, 105.0)), (model(100.0, hyper_of(0.2)), Option(1.0, 105.0)), (model(100.0, 0.2), Option(hyper_of(1.0), 105.0)))
                res = value_and_derivatives(pricer(process..., rfCurve, VibratoSaltando(mc, gl), opt))
                @test all(isapprox.(res, value_and_derivatives(pricer(process..., rfCurve, VibratoMonteCarlo.ConditionalSaltando(mc), opt)); atol = 1e-12))
            end
        end
    end

    @testset "warns when differentiating over λ" begin
        model = KouProcess(0.2, hyper(5.0, 1.0, 1.0, 0.0), 0.3, 30.0, 20.0)
        @test_logs (:warn, r"λ") pricer(model, Underlying(100.0, 0.01), rfCurve, VibratoMonteCarlo.ConditionalSaltando(MonteCarloConfiguration(100, 10)), EuropeanOption(1.0, 105.0))
    end
end
