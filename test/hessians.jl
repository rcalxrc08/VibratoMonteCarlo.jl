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
    # forward over reverse; the default forward mode of Mooncake (nfwd) does not go through the pricers
    mooncake = SecondOrder(AutoMooncakeForward(; config = Mooncake.Config(enable_nfwd = false)), AutoMooncake(; config = nothing))

    @testset "ReverseDiff" begin
        @test ReverseDiff.hessian(gaussian, x0) ≈ ForwardDiff.hessian(gaussian, x0) rtol = 1e-10
        @test ReverseDiff.hessian(subordinated, y0) ≈ ForwardDiff.hessian(subordinated, y0) rtol = 1e-10
    end
    @testset "Mooncake" begin
        # v_mod alone: its second derivative was 0, without an error, when innermost_value was inlined
        weight(x) = VibratoMonteCarlo.v_mod(x[1] * x[2]) * x[2]
        @test hessian(weight, mooncake, [0.3, 0.7]) ≈ ForwardDiff.hessian(weight, [0.3, 0.7]) rtol = 1e-14
        # on Julia 1.10 Mooncake fails with an error on the bitcast of log, which has no rule at second order there
        pure = bs(PureLRM(mc, vb_mc))
        @test hessian(pure, mooncake, x0) ≈ ForwardDiff.hessian(pure, x0) rtol = 1e-10 broken = VERSION < v"1.11"
        @test hessian(subordinated, mooncake, y0) ≈ ForwardDiff.hessian(subordinated, y0) rtol = 1e-10 broken = VERSION < v"1.11"
        # Mooncake has no forward rule for the memmove in the pullback of its own randn! rule, which draws the paths: an error
        @test_broken hessian(gaussian, mooncake, x0) ≈ ForwardDiff.hessian(gaussian, x0) rtol = 1e-10
    end
end
