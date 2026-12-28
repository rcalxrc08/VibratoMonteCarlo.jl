@isdefined(TEST_UTILS_LOADED) || include("utils.jl")
using ReverseDiff, Statistics

# A payoff without a singular_points method, the case the rule is for (#103).
struct DigitalWindow <: FinancialMonteCarlo.EuropeanPayoff{Float64}
    T::Float64
    K_low::Float64
    K_high::Float64
end
Base.broadcastable(option::DigitalWindow) = Ref(option)
FinancialMonteCarlo.payout(S::Real, option::DigitalWindow) = float(option.K_low < S < option.K_high)

# Score-adapted stratified inner integration (#103): same expectation as the exact inner rule, for every design.
@testset "Stratified inner integration" begin
    Stratified = VibratoMonteCarlo.VibratoMonteCarloStratified
    gl = VibratoMonteCarloGaussLegendre()
    r, d, σ, T, K = 0.02, 0.01, 0.2, 1.0, 105.0
    rfCurve = ZeroRate(r)
    bs(σ, S0) = (BlackScholesProcess(σ), Underlying(S0, d))
    S0_h, σ_h = Hyper(100.0, 1.0, 1.0, 0.0), Hyper(σ, 1.0, 1.0, 0.0)
    plain = MonteCarloConfiguration(2000, 5)

    # value, first and second derivative of PureLRM (one inner integral) over the seeds
    pure_lrm(inner, model, opt, seeds; s = FinancialMonteCarlo.StandardMC()) = reduce(hcat, [collect(value_and_derivatives(pricer(model..., rfCurve, PureLRM(MonteCarloConfiguration(2, 1; sampling = s, seed = seed), inner), opt))) for seed in seeds])

    @testset "strata: equal mass of the design density" begin
        # Q(t) = 2 (1 - Φ(t)) inverted at the bounds, the design integrated by a fine trapezoid
        He = (t -> t, t -> t^2 - 1, t -> t^3 - 3t, t -> t^4 - 6t^2 + 3)
        for alpha in (0.0, 0.5, 1.0), profile in ((1, 1, 1, 1), (0, 2))
            M = 8
            survival = Stratified(2M, alpha, profile).survival
            grid = range(0.0, 12.0; length = 200_001)
            half_normal = @. 2 * exp(-grid^2 / 2) / sqrt(2π)
            score = sum(profile[k] .* abs.(He[k].(grid)) ./ sqrt(factorial(k)) for k in eachindex(profile))
            design = @. half_normal * ((1 - alpha) + alpha * score / $(sum(half_normal .* score) * step(grid)))
            masses = [sum(design[@. survival[j+1] < 2 * normcdf(-grid) <= survival[j]]) * step(grid) for j = 1:M]
            @test survival[1] == 1 && survival[end] == 0 && issorted(survival; rev = true)
            @test all(isapprox.(masses, 1 / M; atol = 5e-4)) # the grid step at the bounds
        end
    end

    @testset "unbiased, alpha = $alpha" for alpha in (0.0, 0.5, 1.0)
        n = 4000
        for model in (bs(σ, S0_h), bs(σ_h, 100.0)), opt in (EuropeanOption(T, K), BinaryEuropeanOption(T, K))
            x = pure_lrm(Stratified(8, alpha), model, opt, 1:n)
            reference = collect(value_and_derivatives(pricer(model..., rfCurve, PureLRM(plain, gl), opt)))
            @test all(abs.(vec(mean(x; dims = 2)) .- reference) .< 5 .* vec(std(x; dims = 2)) ./ sqrt(n))
        end
        # a window is a difference of two binaries
        x = pure_lrm(Stratified(8, alpha), bs(σ, S0_h), DigitalWindow(T, 95.0, K), 1:n)
        reference = collect(value_and_derivatives(blsbin(S0_h, 95.0, r, T, σ, d) - blsbin(S0_h, K, r, T, σ, d)))
        @test all(abs.(vec(mean(x; dims = 2)) .- reference) .< 5 .* vec(std(x; dims = 2)) ./ sqrt(n))
    end

    @testset "variance of the gamma against Sobol samples" begin
        # 64 evaluations each: measured ratios 0.06 (call), 0.12 (binary), 0.07 (window)
        for opt in (EuropeanOption(T, K), BinaryEuropeanOption(T, K), DigitalWindow(T, 95.0, K))
            gamma_var(inner, s) = var(pure_lrm(inner, bs(σ, S0_h), opt, 1:500; s = s)[3, :])
            @test gamma_var(Stratified(64), FinancialMonteCarlo.StandardMC()) < 0.4 * gamma_var(VibratoMonteCarloStandard(64), FinancialMonteCarlo.SobolMC())
        end
    end

    @testset "$name against Gauss-Legendre on the same outer paths" for (name, model, method) in (("Black-Scholes", bs(σ, S0_h), Vibrato), ("Heston", heston(σ, S0_h, d), Vibrato), ("Merton", merton(σ, S0_h, d), VibratoSaltando), ("Kou", kou(σ, S0_h, d), VibratoSaltando), ("VG", variance_gamma(σ, S0_h, d), VibratoSaltando), ("NIG", (NormalInverseGaussianProcess(σ, 0.1, 0.01), Underlying(S0_h, d)), VibratoSaltando))
        # the difference has zero mean given the outer paths: over 32 seeds, within 5 standard errors
        for s in (FinancialMonteCarlo.StandardMC(), FinancialMonteCarlo.AntitheticMC(), FinancialMonteCarlo.SobolMC()), opt in (EuropeanOption(T, K), BinaryEuropeanOption(T, K))
            price(seed, inner) = collect(value_and_derivatives(pricer(model..., rfCurve, method(MonteCarloConfiguration(400, 5; sampling = s, seed = seed), inner), opt)))
            difference = reduce(hcat, [price(seed, Stratified(16)) .- price(seed, gl) for seed = 1:32])
            @test all(abs.(vec(mean(difference; dims = 2))) .< 5 .* vec(std(difference; dims = 2)) ./ sqrt(32))
        end
    end

    @testset "number types" begin
        for opt in (EuropeanOption(T, K), BinaryEuropeanOption(T, K))
            price(x) = pricer(bs(x[2], x[1])..., rfCurve, Vibrato(MonteCarloConfiguration(200, 5), Stratified(16)), opt)
            x0 = [100.0, σ]
            by_hyper = value_and_derivatives(price([S0_h, σ]))
            hessian = ForwardDiff.hessian(price, x0)
            @test price(x0) ≈ by_hyper[1] rtol = 1e-12
            @test ForwardDiff.gradient(price, x0)[1] ≈ by_hyper[2] rtol = 1e-10
            @test hessian[1, 1] ≈ by_hyper[3] rtol = 1e-9
            @test hessian[1, 2] ≈ HyperDualNumbers.epsilon12(price([Hyper(100.0, 1.0, 0.0, 0.0), Hyper(σ, 0.0, 1.0, 0.0)])) rtol = 1e-9
            @test ReverseDiff.gradient(price, x0) ≈ ForwardDiff.gradient(price, x0) rtol = 1e-10
            @test DualNumbers.epsilon(price([Dual(100.0, 1.0), σ])) ≈ by_hyper[2] rtol = 1e-10
            @test all(isapprox.(value_and_derivatives(price([taylor_expand(identity, 100.0, order = 3), σ])), by_hyper; rtol = 1e-9))
        end
    end

    @testset "smiles share the samples of a path" begin
        strikes, isCall = [90.0, 100.0, 115.0], [true, false, true]
        for (Smile, Option) in ((FinancialMonteCarlo.EuropeanOptionSmile, EuropeanOption), (FinancialMonteCarlo.BinaryEuropeanOptionSmile, BinaryEuropeanOption)), S0 in (100.0, S0_h)
            price(opt) = pricer(bs(σ, S0)..., rfCurve, Vibrato(plain, Stratified(16)), opt)
            smile, alone = price(Smile(T, strikes, isCall)), price.(Option.(T, strikes, isCall))
            @test all(abs.(smile .- alone) .< 1e-11)
            S0 isa Hyper && @test all(isapprox.(HyperDualNumbers.epsilon12.(smile), HyperDualNumbers.epsilon12.(alone); rtol = 1e-9))
        end
    end

    @testset "seeds" begin
        price(seed) = pricer(bs(σ, 100.0)..., rfCurve, PureLRM(MonteCarloConfiguration(2, 1; seed = seed), Stratified(8)), EuropeanOption(T, K))
        @test price(1) == price(1)
        @test price(1) != price(2)
    end

    @testset "input validation" begin
        @test_throws ArgumentError Stratified(0)
        @test_throws ArgumentError Stratified(8, 1.5)
        @test_throws ArgumentError Stratified(8, NaN)
        @test_throws ArgumentError Stratified(8, 0.5, ())
        @test_throws ArgumentError Stratified(8, 0.5, (0, 0))
        @test_throws ArgumentError Stratified(8, 0.5, (1, -1))
        # CudaMode without CUDA is refused by the keyword constructor of the configuration: built from its fields
        cuda = MonteCarloConfiguration(10, 2, plain.sampling, FinancialMonteCarlo.CudaMode(), plain.rng, plain.reseed)
        for method in (Vibrato, VibratoSaltando, PureLRM)
            @test_throws ArgumentError method(cuda, Stratified(8))
        end
    end
end
