@isdefined(TEST_UTILS_LOADED) || include("utils.jl")
using ReverseDiff
using DifferentiationInterface: AutoMooncake, AutoMooncakeForward, SecondOrder, hessian
using Mooncake: Mooncake

# The second derivatives of the back-ends that the other files test at first order only, against ForwardDiff (#96). Few
# paths: Mooncake compiles for about a minute on each case. Zygote and Enzyme: their own files.
@testset "Hessians" begin
    mc = MonteCarloConfiguration(100, 3)
    vb_mc = VibratoMonteCarloGaussLegendre(16)
    x0 = [100.0, 0.2, 0.02, 0.01] # S0, σ, r, d
    y0 = [x0; 0.2; 1.0] # κ, T
    bs(method) = x -> pricer(BlackScholesProcess(x[2]), Underlying(x[1], x[4]), ZeroRate(x[3]), method, BinaryEuropeanOption(1.0, 105.0))
    gaussian = bs(Vibrato(mc, vb_mc))
    subordinated(y) = pricer(VarianceGammaProcess(y[2], -0.15, y[5]), Underlying(y[1], y[4]), ZeroRate(y[3]), VibratoSaltando(mc, vb_mc), EuropeanOption(y[6], 105.0))
    # Mooncake's own forward over reverse
    mooncake_hessian(f, x) = Mooncake.value_gradient_and_hessian!!(Mooncake.prepare_hessian_cache(f, x), f, x)[3]

    @testset "ReverseDiff" begin
        @test ReverseDiff.hessian(gaussian, x0) ≈ ForwardDiff.hessian(gaussian, x0) rtol = 1e-10
        @test ReverseDiff.hessian(subordinated, y0) ≈ ForwardDiff.hessian(subordinated, y0) rtol = 1e-10
    end
    @testset "Mooncake" begin
        @testset "$name" for (name, f, x) in (("PureLRM", bs(PureLRM(mc, vb_mc)), x0), ("Vibrato", gaussian, x0), ("VibratoSaltando", subordinated, y0))
            @test mooncake_hessian(f, x) ≈ ForwardDiff.hessian(f, x) rtol = 1e-10
        end
        # DifferentiationInterface 0.7 does not call it: it differentiates the gradient, where the rule of an inlined function
        # is lost. The second derivative of v_mod was 0 there, without an error, before FinancialToolbox 0.8.10 (D-011).
        # Internals on purpose: DifferentiationInterface fails on the pricers with paths.
        weight(x) = VibratoMonteCarlo.v_mod(x[1] * x[2]) * x[2]
        nested = SecondOrder(AutoMooncakeForward(; config = Mooncake.Config(enable_nfwd = false)), AutoMooncake(; config = nothing))
        @test hessian(weight, nested, [0.3, 0.7]) ≈ ForwardDiff.hessian(weight, [0.3, 0.7]) rtol = 1e-14
    end
end
