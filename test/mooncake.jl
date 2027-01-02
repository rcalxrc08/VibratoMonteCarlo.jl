@isdefined(TEST_UTILS_LOADED) || include("utils.jl")
using Mooncake

# The first call compiles Mooncake's rules, which takes minutes: few paths, and only two reverse and one forward case.
@testset "Mooncake" begin
    x0 = [100.0, 0.2, 0.02, 0.01] # S0, σ, r, d
    gradient(f, cache) = copy(Mooncake.value_and_gradient!!(cache, f, x0)[2][2])
    forward_config = Mooncake.Config(enable_nfwd = false)

    @testset "reverse, Gaussian last step" begin
        # A binary has no pathwise derivative: all of it comes from the score terms, which need the innermost_value and v_mod rules.
        f(x) = pricer(BlackScholesProcess(x[2]), Underlying(x[1], x[4]), ZeroRate(x[3]), Vibrato(MonteCarloConfiguration(200, 5), VibratoMonteCarloGaussLegendre()), BinaryEuropeanOption(1.0, 105.0))
        @test gradient(f, Mooncake.prepare_gradient_cache(f, x0)) ≈ ForwardDiff.gradient(f, x0) rtol = 1e-12
    end

    @testset "reverse, stratified samples" begin
        # the design of the strata, built in the differentiated function, is a constant (#103)
        f(x) = pricer(BlackScholesProcess(x[2]), Underlying(x[1], x[4]), ZeroRate(x[3]), Vibrato(MonteCarloConfiguration(200, 5), VibratoMonteCarlo.VibratoMonteCarloStratified(16)), BinaryEuropeanOption(1.0, 105.0))
        @test gradient(f, Mooncake.prepare_gradient_cache(f, x0)) ≈ ForwardDiff.gradient(f, x0) rtol = 1e-12
    end

    @testset "reverse, $name" for (name, method, option) in (
        ("smile on random samples", Vibrato(MonteCarloConfiguration(600, 5; sampling = FinancialMonteCarlo.AntitheticMC()), VibratoMonteCarloStandard(16)), FinancialMonteCarlo.BinaryEuropeanOptionSmile(1.0, [90.0, 105.0], [true, false])),
        ("American bridge", Vibrato(MonteCarloConfiguration(600, 5), VibratoMonteCarloGaussLegendre()), AmericanOption(1.0, 105.0, false))
    )
        # the moments of the payoff are a constant, and the sum per path is differentiated (#147), over more than one block of paths
        f(x) = sum(pricer(BlackScholesProcess(x[2]), Underlying(x[1], x[4]), ZeroRate(x[3]), method, option))
        @test gradient(f, Mooncake.prepare_gradient_cache(f, x0)) ≈ ForwardDiff.gradient(f, x0) rtol = 1e-12
    end

    @testset "reverse, law of the subordinator" begin
        # Mooncake sees floats: κ and T need their score terms even though carries_derivatives(::AbstractFloat) is false for the other backends.
        y0 = [x0; 0.2; 1.0] # κ, T
        f(y) = pricer(VarianceGammaProcess(y[2], -0.15, y[5]), Underlying(y[1], y[4]), ZeroRate(y[3]), VibratoSaltando(MonteCarloConfiguration(200, 5), VibratoMonteCarloGaussLegendre()), EuropeanOption(y[6], 105.0))
        @test copy(Mooncake.value_and_gradient!!(Mooncake.prepare_gradient_cache(f, y0), f, y0)[2][2]) ≈ ForwardDiff.gradient(f, y0) rtol = 1e-12
    end

    @testset "reverse, frozen exercise policy" begin
        # the regressions and the draws of the policy are a constant (#128), the random inner rule draws in both passes
        f(x) = pricer(HestonProcess(x[2], 0.3, 0.0, 2.0, -0.5, 0.09), Underlying(x[1], x[4]), ZeroRate(x[3]), Vibrato(MonteCarloConfiguration(200, 5), VibratoMonteCarloStandard(16)), AmericanOption(1.0, 105.0, false))
        @test gradient(f, Mooncake.prepare_gradient_cache(f, x0)) ≈ ForwardDiff.gradient(f, x0) rtol = 1e-12
    end

    @testset "forward, FFT density" begin
        f(x) = pricer(variance_gamma(x[2], x[1], x[4])..., ZeroRate(x[3]), Vibrato(MonteCarloConfiguration(200, 2), VibratoMonteCarloAnalytic()), EuropeanOption(1.0, 105.0))
        reference = [HyperDualNumbers.epsilon1(f(Hyper.(x0, Float64.(eachindex(x0) .== i), Float64.(eachindex(x0) .== i), 0.0))) for i in eachindex(x0)]
        @test gradient(f, Mooncake.prepare_derivative_cache(f, x0; config = forward_config)) ≈ reference rtol = 1e-12
        @test ForwardDiff.gradient(f, x0) ≈ reference rtol = 1e-12 # FinancialFFT < 0.2 conjugated the partials of fft!
    end
end
