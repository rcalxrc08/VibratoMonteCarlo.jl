@isdefined(TEST_UTILS_LOADED) || include("utils.jl")
using ReverseDiff

# PureLRM on Black-Scholes is a single inner integral, so with VibratoMonteCarloGaussLegendre it matches the closed form
# up to the quadrature error, for every order and number type.
@testset "Gauss-Legendre inner integration" begin
    gl = VibratoMonteCarloGaussLegendre(48) # down to rounding: the default has fewer nodes (#106)
    mc = MonteCarloConfiguration(1, 1)
    r, d, σ = 0.02, 0.01, 0.2
    rfCurve = ZeroRate(r)
    bs(σ, S0) = (BlackScholesProcess(σ), Underlying(S0, d))

    @testset "PureLRM against blsprice and blsbin" begin
        # Maximum error observed 1.3e-10 (volga of a call, T = 5): elsewhere ≈ 1e-14.
        for T in (0.01, 1.0, 5.0), K in (40.0, 105.0, 1000.0), isCall in (true, false)
            for (S0, σ_) in ((hyper(100.0, 1.0, 1.0, 0.0), σ), (100.0, hyper(σ, 1.0, 1.0, 0.0)))
                res = value_and_derivatives(pricer(bs(σ_, S0)..., rfCurve, PureLRM(mc, gl), EuropeanOption(T, K, isCall)))
                @test all(isapprox.(res, value_and_derivatives(blsprice(S0, K, r, T, σ_, d, isCall)); atol = 1e-9, rtol = 1e-9))
                res = value_and_derivatives(pricer(bs(σ_, S0)..., rfCurve, PureLRM(mc, gl), BinaryEuropeanOption(T, K, isCall)))
                @test all(isapprox.(res, value_and_derivatives(blsbin(S0, K, r, T, σ_, d, isCall)); atol = 1e-9, rtol = 1e-9))
            end
        end
    end

    @testset "number types" begin
        S0, K, T = 100.0, 105.0, 1.0
        opt = EuropeanOption(T, K)
        price(x) = pricer(bs(x[2], x[1])..., rfCurve, PureLRM(mc, gl), opt)
        price_ref(x) = blsprice(x[1], K, r, T, x[2], d)
        @test ForwardDiff.hessian(price, [S0, σ]) ≈ ForwardDiff.hessian(price_ref, [S0, σ]) atol = 1e-9
        @test ReverseDiff.gradient(price, [S0, σ]) ≈ ForwardDiff.gradient(price_ref, [S0, σ]) atol = 1e-11
        @test DualNumbers.epsilon(price([Dual(S0, 1.0), σ])) ≈ DualNumbers.epsilon(price_ref([Dual(S0, 1.0), σ])) atol = 1e-12
        S0_t = taylor_expand(identity, S0, order = 5)
        @test price([S0_t, σ]).coeffs ≈ price_ref([S0_t, σ]).coeffs atol = 1e-12
    end

    # The default count: the bounds of the docstring, on the closed forms (derivatives in S0 and σ up to the third order) (#106)
    @testset "default nodes" begin
        @test VibratoMonteCarloGaussLegendre() == VibratoMonteCarloGaussLegendre(32)
        derivatives(x) = [getcoeff(x, q) * factorial(q) for q = 0:3]
        S0_t, σ_t = taylor_expand(identity, 100.0; order = 3), taylor_expand(identity, σ; order = 3)
        for T in (0.1, 1.0, 5.0), Option in (EuropeanOption, BinaryEuropeanOption), (S0, σ_) in ((S0_t, σ), (100.0, σ_t))
            res = derivatives(pricer(bs(σ_, S0)..., rfCurve, PureLRM(mc, VibratoMonteCarloGaussLegendre()), Option(T, 105.0)))
            closed_form = Option === EuropeanOption ? blsprice : blsbin
            ref = derivatives(closed_form(S0, 105.0, r, T, σ_, d, true))
            @test all(abs.(res .- ref) .<= (1e-10, 1e-8, 1e-6, 1e-5) .* abs.(ref))
        end
    end

    @testset "smile" begin
        S0 = hyper(100.0, 1.0, 1.0, 0.0)
        K, isCall = [95.0, 105.0, 120.0], [true, true, false]
        res = pricer(bs(σ, S0)..., rfCurve, PureLRM(mc, gl), FinancialMonteCarlo.EuropeanOptionSmile(1.0, K, isCall))
        for (i, opt) in enumerate(EuropeanOption.(1.0, K, isCall))
            @test all(isapprox.(value_and_derivatives(res[i]), value_and_derivatives(pricer(bs(σ, S0)..., rfCurve, PureLRM(mc, gl), opt)); atol = 1e-12))
        end
    end
end
