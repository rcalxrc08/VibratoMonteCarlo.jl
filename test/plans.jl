@isdefined(TEST_UTILS_LOADED) || include("utils.jl")
import Mooncake, Enzyme

# The pricing plans of FinancialMonteCarlo (init, solve, with_model, with_market) with the methods of this package: the
# generic plan calls pricer at every solve, so the prices and their derivatives are the same to the last bit, on a plan
# built with the plain numbers.
@testset "Pricing plans" begin
    mc = MonteCarloConfiguration(200, 5)
    inner = VibratoMonteCarloGaussLegendre(24)
    zero_rate = ZeroRate(0.02)
    european, binary = EuropeanOption(1.0, 105.0), BinaryEuropeanOption(1.0, 105.0)
    smile = FinancialMonteCarlo.EuropeanOptionSmile(1.0, [90.0, 105.0], [false, true])
    cases = (("Vibrato", Vibrato(mc, inner), σ -> BlackScholesProcess(σ), (european, binary, smile, AmericanOption(1.0, 105.0, false))), ("VibratoSaltando", VibratoSaltando(mc, inner), σ -> KouProcess(σ, 5.0, 0.3, 30.0, 20.0), (european, binary, smile)), ("PureLRM", PureLRM(mc, inner), σ -> BlackScholesProcess(σ), (european, binary, smile)), ("FFT density", PureLRM(mc, VibratoMonteCarloAnalytic()), σ -> VarianceGammaProcess(σ, 0.1, 0.2), (european, binary, smile)))
    @testset "$name, $(nameof(typeof(payoff)))" for (name, method, model, payoffs) in cases, payoff in payoffs
        plan = init(method, model(0.2), Underlying(100.0, 0.01), zero_rate)
        price(x) = pricer(model(x[2]), Underlying(x[1], 0.01), zero_rate, method, payoff)
        planned(x) = solve(with_market(with_model(plan, model(x[2])), Underlying(x[1], 0.01), zero_rate), payoff)
        x = [110.0, 0.25]
        @test @inferred(solve(plan, payoff)) == price([100.0, 0.2])
        @test planned(x) == price(x)
        derivatives(f) = payoff === smile ? ForwardDiff.jacobian(f, x) : ForwardDiff.gradient(f, x)
        @test derivatives(planned) == derivatives(price)
    end

    # A binary has no pathwise derivative: the whole gradient comes from the score terms, which the back-ends that
    # differentiate floats dropped silently before their rules (#97).
    @testset "score terms, Mooncake and Enzyme" begin
        plan = init(Vibrato(mc, inner), BlackScholesProcess(0.2), Underlying(100.0, 0.01), zero_rate)
        delta_vega(x) = solve(with_market(with_model(plan, BlackScholesProcess(x[2])), Underlying(x[1], 0.01), zero_rate), binary)
        x = [110.0, 0.25]
        reference = ForwardDiff.gradient(delta_vega, x)
        @test Mooncake.value_and_gradient!!(Mooncake.prepare_gradient_cache(delta_vega, x), delta_vega, x)[2][2] ≈ reference rtol = 1e-12
        for mode in (Enzyme.Forward, Enzyme.Reverse)
            @test collect(Enzyme.gradient(Enzyme.set_runtime_activity(mode), Enzyme.Const(delta_vega), x)[1]) ≈ reference rtol = 1e-12
        end
    end
end
