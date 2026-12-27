@isdefined(TEST_UTILS_LOADED) || include("utils.jl")
using Statistics

# variance and confinter of the methods that simulate paths (#76). The reference of a variance is the spread of the price
# over independent seeds: Nseeds prices give it within sqrt(2 / Nseeds), 10%, so 40% is four standard deviations.
@testset "Error estimates" begin
    zero_rate = ZeroRate(0.02)
    standard, antithetic = FinancialMonteCarlo.StandardMC(), FinancialMonteCarlo.AntitheticMC()
    gl = VibratoMonteCarloGaussLegendre(16)
    bs = (BlackScholesProcess(0.2), Underlying(100.0, 0.01))
    call = EuropeanOption(1.0, 105.0)
    smile = FinancialMonteCarlo.EuropeanOptionSmile(1.0, [90.0, 105.0], [true, false])
    config(sampling; Nsim = 500, seed = 1) = MonteCarloConfiguration(Nsim, 4; sampling = sampling, seed = seed)
    cases = [("Vibrato, Black-Scholes", bs, mc -> Vibrato(mc, gl)), ("Vibrato, Black-Scholes, MC inner", bs, mc -> Vibrato(mc, VibratoMonteCarloStandard(4))), ("Vibrato, Heston", heston(0.2, 100.0, 0.01), mc -> Vibrato(mc, gl)), ("Vibrato, FFT density", kou(0.2, 100.0, 0.01), mc -> Vibrato(mc, VibratoMonteCarloAnalytic(50))), ("VibratoSaltando, Kou", kou(0.2, 100.0, 0.01), mc -> VibratoSaltando(mc, gl)), ("VibratoSaltando, VG", variance_gamma(0.2, 100.0, 0.01), mc -> VibratoSaltando(mc, gl)), ("Conditional", bs, VibratoMonteCarlo.Conditional), ("ConditionalSaltando, VG", variance_gamma(0.2, 100.0, 0.01), VibratoMonteCarlo.ConditionalSaltando)]
    @testset "$name, $(nameof(typeof(sampling)))" for (name, model, method) in cases, sampling in (standard, antithetic)
        estimate = mean(seed -> variance(model..., zero_rate, method(config(sampling; seed = seed)), call), 1:20)
        spread = 500 * var([pricer(model..., zero_rate, method(config(sampling; seed = seed)), call) for seed = 1:200])
        @test estimate ≈ spread rtol = 0.4
        # the interval is around the price
        lower, upper = @inferred confinter(model..., zero_rate, method(config(sampling)), call)
        @test (lower + upper) / 2 ≈ pricer(model..., zero_rate, method(config(sampling)), call) rtol = 1e-12
    end
    @testset "Closed form, $(nameof(typeof(sampling)))" for sampling in (standard, antithetic)
        exact = blsprice(100.0, 105.0, 0.02, 1.0, 0.2, 0.01)
        inside(alpha) = count(seed -> (interval = confinter(bs..., zero_rate, Vibrato(config(sampling; seed = seed), gl), call, alpha); interval[1] < exact < interval[2]), 1:500) / 500
        @test inside(99 // 100) > 0.97
        @test 0.83 < inside(0.9) < 0.97
    end
    # antithetic pairs cut the variance of a monotone payoff; the draws of the inner integration add to it
    @test variance(bs..., zero_rate, Vibrato(config(antithetic; Nsim = 5000), gl), call) < 0.8 * variance(bs..., zero_rate, Vibrato(config(standard; Nsim = 5000), gl), call)
    @test variance(bs..., zero_rate, Vibrato(config(standard; Nsim = 5000), VibratoMonteCarloStandard(1)), call) > 1.2 * variance(bs..., zero_rate, Vibrato(config(standard; Nsim = 5000), gl), call)
    @testset "Smile, $name" for (name, model, method) in (("Gaussian", bs, Vibrato(config(antithetic), gl)), ("FFT density", kou(0.2, 100.0, 0.01), Vibrato(config(antithetic), VibratoMonteCarloAnalytic(50))))
        options = [EuropeanOption(1.0, 90.0, true), EuropeanOption(1.0, 105.0, false)]
        variances, intervals = variance(model..., zero_rate, method, smile), confinter(model..., zero_rate, method, smile)
        @test variances isa Vector{Float64} && intervals isa Vector{Tuple{Float64, Float64}}
        @test variances ≈ [variance(model..., zero_rate, method, option) for option in options] rtol = 1e-10
        @test all(isapprox.(collect.(intervals), [collect(confinter(model..., zero_rate, method, option)) for option in options]; rtol = 1e-10))
    end
    for (model, method) in ((bs, Vibrato(config(antithetic), gl)), (kou(0.2, 100.0, 0.01), Vibrato(config(antithetic), VibratoMonteCarloAnalytic(50))))
        @test (@inferred variance(model..., zero_rate, method, smile)) isa Vector{Float64}
        @test (@inferred confinter(model..., zero_rate, method, smile)) isa Vector{Tuple{Float64, Float64}}
    end
    @testset "Surface" begin
        surface = FinancialMonteCarlo.EuropeanOptionSurface([0.5, 1.0], [[90.0, 105.0], [90.0, 105.0]], [[true, false], [true, false]])
        method = Vibrato(config(standard), gl)
        @test variance(bs..., zero_rate, method, surface)[3:4] ≈ variance(bs..., zero_rate, method, FinancialMonteCarlo.EuropeanOptionSmile(1.0, [90.0, 105.0], [true, false])) rtol = 1e-12
    end
    @testset "Float32" begin
        method = Vibrato(config(standard), gl)
        for option in (EuropeanOption(1.0f0, 105.0f0), FinancialMonteCarlo.EuropeanOptionSmile(1.0f0, [90.0f0, 105.0f0], [true, false]))
            @test eltype(variance(BlackScholesProcess(0.2f0), Underlying(100.0f0, 0.01f0), ZeroRate(0.02f0), method, option)) == Float32
            @test eltype(first(confinter(BlackScholesProcess(0.2f0), Underlying(100.0f0, 0.01f0), ZeroRate(0.02f0), method, option))) == Float32
        end
    end
    # no silent number where there is no estimate
    @testset "Refused" begin
        for estimate in (variance, confinter)
            @test_throws "PureLRM" estimate(bs..., zero_rate, PureLRM(config(standard), gl), call)
            @test_throws "AmericanOption" estimate(bs..., zero_rate, Vibrato(config(standard), gl), AmericanOption(1.0, 100.0))
            @test_throws "derivatives" estimate(BlackScholesProcess(ForwardDiff.Dual(0.2, 1.0)), bs[2], zero_rate, Vibrato(config(standard), gl), call)
            @test_throws "derivatives" estimate(BlackScholesProcess(hyper(0.2, 1.0, 1.0, 0.0)), bs[2], zero_rate, Vibrato(config(standard), gl), smile)
        end
    end
end
