@isdefined(TEST_UTILS_LOADED) || include("utils.jl")
using Enzyme: Enzyme

# Enzyme differentiates the floats themselves (#97): without the EnzymeCore extension every score term was dropped and the
# gradients were wrong without an error. The first call compiles, tens of seconds per case: few paths and few cases.
# Runtime activity: Julia 1.10 and 1.11 need it on most cases, Julia 1.13 for the Hessians only.
@testset "Enzyme" begin
    mc = MonteCarloConfiguration(200, 5)
    x0 = [100.0, 0.2, 0.02, 0.01] # S0, σ, r, d
    y0 = [x0; 0.2; 1.0] # κ, T
    bs(method, option) = x -> pricer(BlackScholesProcess(x[2]), Underlying(x[1], x[4]), ZeroRate(x[3]), method, option)
    # A binary has no pathwise derivative: all of it comes from the score terms.
    gaussian = bs(Vibrato(mc, VibratoMonteCarloGaussLegendre(24)), BinaryEuropeanOption(1.0, 105.0))
    subordinated(y) = pricer(VarianceGammaProcess(y[2], -0.15, y[5]), Underlying(y[1], y[4]), ZeroRate(y[3]), VibratoSaltando(mc, VibratoMonteCarloGaussLegendre(24)), EuropeanOption(y[6], 105.0))
    fft_density(x) = pricer(VarianceGammaProcess(x[2], -0.15, 0.2), Underlying(x[1], x[4]), ZeroRate(x[3]), PureLRM(mc, VibratoMonteCarloAnalytic()), BinaryEuropeanOption(1.0, 105.0))
    stratified = bs(Vibrato(mc, VibratoMonteCarlo.VibratoMonteCarloStratified(16)), BinaryEuropeanOption(1.0, 105.0))
    american = bs(Vibrato(mc, VibratoMonteCarloGaussLegendre(24)), AmericanOption(1.0, 105.0, false))
    # the frozen exercise policy is a constant (#128): Enzyme failed on its regressions in reverse mode.
    # A Heston model whose paths stay away from the variance floor, where the derivatives are rounding noise (method_limits.md).
    frozen(model, vb_mc) = x -> pricer(model(x[2]), Underlying(x[1], x[4]), ZeroRate(x[3]), Vibrato(mc, vb_mc), AmericanOption(1.0, 105.0, false))
    frozen_heston = frozen(σ -> HestonProcess(σ, 0.3, 0.0, 2.0, -0.5, 0.09), VibratoMonteCarloStandard(16))
    frozen_kou = frozen(σ -> KouProcess(σ, 3.0, 0.4, 20.0, 25.0), VibratoMonteCarloAnalytic())
    forward, reverse = Enzyme.set_runtime_activity(Enzyme.Forward), Enzyme.set_runtime_activity(Enzyme.Reverse)
    gradient(mode, f, x) = collect(Enzyme.gradient(mode, Enzyme.Const(f), x)[1])

    # With Enzyme loaded, the weight of a float stays a constant outside the code that Enzyme compiles. Internals on
    # purpose: a price would not change, only its cost. Before the first gradient: on Julia 1.11 the code that Enzyme
    # compiled leaks into later calls (references/autodiff.md).
    @test VibratoMonteCarlo.v_mod(0.3) === 1.0 && !VibratoMonteCarlo.carries_derivatives(0.3)

    @testset "$name" for (name, f, x) in (("Gaussian last step", gaussian, x0), ("stratified samples", stratified, x0), ("law of the subordinator", subordinated, y0), ("FFT density", fft_density, x0), ("American step", american, x0), ("American, Heston", frozen_heston, x0), ("American, Kou", frozen_kou, x0))
        reference = ForwardDiff.gradient(f, x)
        @test gradient(forward, f, x) ≈ reference rtol = 1e-12
        @test gradient(reverse, f, x) ≈ reference rtol = 1e-12
    end

    # forward over reverse
    @testset "Hessian, $name" for (name, f, x) in (("Gaussian last step", gaussian, x0), ("law of the subordinator", subordinated, y0))
        inner(x) = Enzyme.gradient(reverse, Enzyme.Const(f), x)[1]
        @test Enzyme.gradient(forward, Enzyme.Const(inner), x)[1] ≈ ForwardDiff.hessian(f, x) rtol = 1e-10
    end
end
