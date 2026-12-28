@isdefined(TEST_UTILS_LOADED) || include("utils.jl")

# The Gaussian rules integrate blocks of paths by payoff moments when the number type tells the order of its derivatives, and
# node by node when it does not, as TaylorSeries: the same integral on the same paths (src/03_inner_integration/path_blocks.jl).
# A payoff of the user on FinancialMonteCarlo's vanilla_payout: a Float64 or a dual when only the maturity is a dual number.
struct VanillaPut{num1 <: Number, num2 <: Number} <: FinancialMonteCarlo.EuropeanPayoff{num1}
    T::num1
    K::num2
    isCall::Bool
end
FinancialMonteCarlo.payout(S::Number, option::VanillaPut) = FinancialMonteCarlo.vanilla_payout(S, option.K, option)

@testset "Blocks of paths against node by node" begin
    r, d, T = ZeroRate(0.02), 0.01, 1.0
    # more than two blocks of 512, the last one not full
    paths(sampling) = MonteCarloConfiguration(1100, 2; sampling = sampling)
    standard, antithetic, sobol = paths(FinancialMonteCarlo.StandardMC()), paths(FinancialMonteCarlo.AntitheticMC()), paths(FinancialMonteCarlo.SobolMC())
    call, put, binary = EuropeanOption(T, 105.0), EuropeanOption(T, 105.0, false), BinaryEuropeanOption(T, 95.0)
    smile = FinancialMonteCarlo.EuropeanOptionSmile(T, [90.0, 105.0], [true, false])
    # x moves the spot and the volatility: every coefficient of the weight carries derivatives
    bs(x, method, option) = pricer(BlackScholesProcess(0.2 * x), Underlying(100.0 * x, d), r, method, option)
    kou_model(x, method, option) = pricer(kou(0.2 * x, 100.0 * x, d)..., r, method, option)
    # a price or the vector of a smile (a Taylor1 is iterable itself)
    prices(x::AbstractVector) = x
    prices(x) = [x]
    hyper_one, taylor_one = Hyper(1.0, 1.0, 1.0, 0.0), taylor_expand(identity, 1.0; order = 2)

    rules = (("Standard", VibratoMonteCarloStandard(12)), ("Analytic", VibratoMonteCarloAnalytic(40, -7.0, 7.0)), ("Gauss-Hermite", VibratoMonteCarlo.VibratoMonteCarloGaussHermite(40)), ("Gauss-Legendre", VibratoMonteCarloGaussLegendre()), ("Stratified", VibratoMonteCarlo.VibratoMonteCarloStratified(12)))
    @testset "$name, $(nameof(typeof(mc.sampling)))" for (name, rule) in rules, mc in (name == "Standard" ? (standard, antithetic, sobol) : (standard,))
        for (price, method) in ((bs, Vibrato(mc, rule)), (kou_model, VibratoSaltando(mc, rule))), option in (call, put, binary, smile)
            blocks, nodes = prices(price(hyper_one, method, option)), prices(price(taylor_one, method, option))
            for (block, node) in zip(blocks, nodes)
                @test all(isapprox.(value_and_derivatives(block), value_and_derivatives(node); rtol = 1e-10, atol = 1e-10))
            end
            # the price without derivatives takes another branch: only Σ w p
            @test all(isapprox.(prices(price(1.0, method, option)), map(x -> x.value, blocks); rtol = 1e-13))
        end
    end

    # Many samples per path: the blocks of the random rules are shorter, 32 paths here.
    @testset "1000 samples, $(nameof(typeof(sampling)))" for sampling in (FinancialMonteCarlo.StandardMC(), FinancialMonteCarlo.AntitheticMC(), FinancialMonteCarlo.SobolMC())
        method = Vibrato(MonteCarloConfiguration(70, 2; sampling = sampling), VibratoMonteCarloStandard(1000))
        for (block, node) in zip(bs(hyper_one, method, smile), bs(taylor_one, method, smile))
            @test all(isapprox.(value_and_derivatives(block), value_and_derivatives(node); rtol = 1e-10, atol = 1e-10))
        end
    end

    @testset "third derivative" begin
        price(x) = bs(x, Vibrato(standard, VibratoMonteCarloGaussLegendre()), binary)
        D(f) = x -> ForwardDiff.derivative(f, x)
        @test D(D(D(price)))(1.0) ≈ 6 * price(taylor_expand(identity, 1.0; order = 3))[3] rtol = 1e-9
    end

    # The bridge between the exercise dates takes the same moments.
    @testset "American put" begin
        method, option = Vibrato(MonteCarloConfiguration(1100, 6), VibratoMonteCarloGaussLegendre()), AmericanOption(T, 105.0, false)
        block, node = bs(hyper_one, method, option), bs(taylor_one, method, option)
        @test all(isapprox.(value_and_derivatives(block), value_and_derivatives(node); rtol = 1e-9))
        @test bs(1.0, method, option) ≈ block.value rtol = 1e-13
    end

    # Wrong prices with AVX-512 on Julia 1.12 and 1.13 (#136): ivdep on a loop over a payoff that is not inferred.
    @testset "payoff of the user, dual maturity" begin
        price(x) = bs(1.0, Vibrato(standard, VibratoMonteCarloAnalytic(40)), VanillaPut(x, 105.0, false))
        theta = ForwardDiff.derivative(price, T)
        for (x, derivative) in ((dual(T, 1.0), DualNumbers.epsilon), (Hyper(T, 1.0, 0.0, 0.0), y -> y.epsilon1))
            @test price(x).value ≈ price(T) rtol = 1e-12
            @test derivative(price(x)) ≈ theta rtol = 1e-10
        end
    end

    # Internals on purpose: a price does not tell a dropped node from one of weight zero, only its time does (#77).
    @testset "no weight below floatmin, $F" for F in (Float32, Float64)
        for rule in (VibratoMonteCarlo.VibratoMonteCarloGaussHermite(200), VibratoMonteCarloAnalytic(200, -15.0, 15.0))
            z, w = VibratoMonteCarlo.init_lrm_vec(rule, standard, F[1, 2])
            @test length(z) == length(w) && all(>=(floatmin(F)), w)
            @test sum(w) ≈ (rule isa VibratoMonteCarloAnalytic ? 1 : sqrt(π)) rtol = 10 * eps(F)
        end
    end
end
