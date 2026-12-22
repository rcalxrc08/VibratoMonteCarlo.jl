@isdefined(TEST_UTILS_LOADED) || include("utils.jl")
using Zygote: Zygote

# Zygote differentiates the floats themselves (#97): the rules of src/03_inner_integration/chain_rules.jl keep the score
# terms. It does not support mutation: PureLRM only, a clear error for the methods that simulate paths.
@testset "Zygote" begin
    mc = MonteCarloConfiguration(200, 5)
    x0 = [100.0, 0.2, 0.02, 0.01] # S0, σ, r, d
    binary = BinaryEuropeanOption(1.0, 105.0)
    smile = FinancialMonteCarlo.BinaryEuropeanOptionSmile(1.0, [95.0, 105.0], [true, false])
    bs(method, option) = x -> sum(pricer(BlackScholesProcess(x[2]), Underlying(x[1], x[4]), ZeroRate(x[3]), method, option))
    vg(method, option) = x -> pricer(VarianceGammaProcess(x[2], -0.15, 0.2), Underlying(x[1], x[4]), ZeroRate(x[3]), method, option)

    @testset "PureLRM, $(nameof(typeof(vb_mc)))" for vb_mc in (VibratoMonteCarloStandard(16), VibratoMonteCarloAnalytic(), VibratoMonteCarloGaussLegendre(24), VibratoMonteCarlo.VibratoMonteCarloStratified(16)), option in (binary, smile)
        f = bs(PureLRM(mc, vb_mc), option)
        @test Zygote.gradient(f, x0)[1] ≈ ForwardDiff.gradient(f, x0) rtol = 1e-12
    end
    @testset "PureLRM, FFT density" begin
        f = vg(PureLRM(mc, VibratoMonteCarloAnalytic()), binary)
        @test Zygote.gradient(f, x0)[1] ≈ ForwardDiff.gradient(f, x0) rtol = 1e-12
    end
    @testset "Hessian" begin
        f = bs(PureLRM(mc, VibratoMonteCarloGaussLegendre(24)), binary)
        @test Zygote.hessian(f, x0) ≈ ForwardDiff.hessian(f, x0) rtol = 1e-10
    end
    @testset "methods with paths" begin
        gl = VibratoMonteCarloGaussLegendre(24)
        for f in (bs(Vibrato(mc, gl), binary), bs(Vibrato(mc, gl), AmericanOption(1.0, 105.0, false)), bs(VibratoMonteCarlo.Conditional(mc), binary), vg(VibratoSaltando(mc, gl), binary), vg(VibratoMonteCarlo.ConditionalSaltando(mc), binary))
            @test_throws "Zygote differentiates PureLRM only" Zygote.gradient(f, x0)
        end
    end
end
