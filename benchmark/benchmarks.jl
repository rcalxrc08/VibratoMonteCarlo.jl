# The benchmark suite, `SUITE[case][task]`, with the public functions only. AirspeedVelocity.jl compares it with master on every pull request
# (Benchmark.yml). A row for each path of the package, and not every number type on every case: how a row is chosen is in benchmark/CONTEXT.md.
#   price, price in Float32    every inner rule, every kind of model and of last step
#   gradient, second derivative    in (S0, σ, r) and in S0: of a binary option too, which only these methods give
using BenchmarkTools, VibratoMonteCarlo, FinancialMonteCarlo, ForwardDiff, HyperDualNumbers, Mooncake, Zygote, Enzyme
const FMC = FinancialMonteCarlo
const VMC = VibratoMonteCarlo
# half a second per benchmark, set before the suite is built: each benchmark copies the parameters when it is created
BenchmarkTools.DEFAULT_PARAMETERS.seconds = 0.5

const SUITE = BenchmarkGroup()
const X = [100.0, 0.2, 0.02]

# The tasks of a case. price(S0, σ, r, F): the constants of the case in the type F
function add!(price, name, tasks...)
    total(x) = sum(price(x[1], x[2], x[3], Float64))
    for task in tasks
        SUITE[name][string(task)] = if task == "price"
            @benchmarkable $price(100.0, 0.2, 0.02, Float64)
        elseif task == "price, Float32"
            @benchmarkable $price(100.0f0, 0.2f0, 0.02f0, Float32)
        elseif task == "ForwardDiff gradient"
            @benchmarkable ForwardDiff.gradient($total, $X)
        elseif task == "HyperDualNumbers second derivative"
            @benchmarkable $price(Hyper(100.0, 1.0, 1.0, 0.0), 0.2, 0.02, Float64)
        elseif task == "Mooncake gradient"
            @benchmarkable Mooncake.value_and_gradient!!($(Mooncake.prepare_gradient_cache(total, X)), $total, $X)
        elseif task == "Zygote gradient"
            @benchmarkable Zygote.gradient($total, $X)
        elseif task == "Enzyme gradient"
            @benchmarkable Enzyme.gradient($(Enzyme.set_runtime_activity(Enzyme.Reverse)), $(Enzyme.Const(total)), $X)
        end
    end
    return nothing
end
priced(model, method, payoff) = (S0, σ, r, F) -> pricer(model(σ, F), Underlying(S0, F(0.01)), ZeroRate(r), method, payoff(F))
const PRICES, GRADIENT, SECOND = ("price", "price, Float32"), "ForwardDiff gradient", "HyperDualNumbers second derivative"

call(F) = EuropeanOption(F(1), F(105))
binary(F) = BinaryEuropeanOption(F(1), F(105))
smile(F) = FMC.EuropeanOptionSmile(F(1), collect(F, 80:5:120), fill(true, 9))
put(F) = AmericanOption(F(1), F(105), false)

black_scholes(σ, F) = BlackScholesProcess(σ)
heston(σ, F) = HestonProcess(F(0.3), σ, F(0), F(2), F(-0.5), F(0.04))
kou(σ, F) = KouProcess(σ, F(3), F(0.4), F(20), F(25))
variance_gamma(σ, F) = VarianceGammaProcess(σ, F(-0.1), F(0.2))

const GAUSS_LEGENDRE, ANALYTIC, STANDARD = VibratoMonteCarloGaussLegendre(), VibratoMonteCarloAnalytic(50, -7.0, 7.0), VibratoMonteCarloStandard(20)
const mc = MonteCarloConfiguration(20_000, 10)

# the inner rules, on the cheapest model: the price of an option and of a smile, a gradient of each rule
for (rule_name, rule) in ("Gauss-Legendre" => GAUSS_LEGENDRE, "Analytic 50" => ANALYTIC, "Gauss-Hermite 200" => VMC.VibratoMonteCarloGaussHermite(200), "Standard 20" => STANDARD, "Stratified 32" => VMC.VibratoMonteCarloStratified(32))
    add!(priced(black_scholes, Vibrato(mc, rule), call), "BlackScholes, $rule_name, call", PRICES..., GRADIENT)
    add!(priced(black_scholes, Vibrato(mc, rule), smile), "BlackScholes, $rule_name, smile of 9", "price")
end
# many samples per path: the blocks of paths are shorter
add!(priced(black_scholes, Vibrato(MonteCarloConfiguration(2_000, 10), VibratoMonteCarloStandard(2000)), call), "BlackScholes, Standard 2000, call", "price", GRADIENT)
# the models: a last step that is Gaussian, with jumps, with a random time; then the closed forms of the inner integral and the density by FFT
add!(priced(heston, Vibrato(mc, GAUSS_LEGENDRE), smile), "Heston, Gauss-Legendre, smile of 9", PRICES..., GRADIENT, SECOND)
add!(priced(kou, VibratoSaltando(mc, GAUSS_LEGENDRE), smile), "Kou saltando, Gauss-Legendre, smile of 9", PRICES..., GRADIENT, SECOND)
add!(priced(kou, VibratoSaltando(mc, STANDARD), call), "Kou saltando, Standard 20, call", "price")
add!(priced(black_scholes, VMC.Conditional(mc), call), "BlackScholes, closed form, call", "price", GRADIENT)
add!(priced(kou, VMC.ConditionalSaltando(mc), call), "Kou saltando, closed form, call", "price", SECOND)
add!(priced(variance_gamma, VMC.ConditionalSaltando(mc), call), "VarianceGamma saltando, closed form, call", "price", GRADIENT)
add!(priced(kou, Vibrato(mc, ANALYTIC), call), "Kou, FFT density, call", "price", SECOND)
add!(priced(variance_gamma, Vibrato(mc, ANALYTIC), call), "VarianceGamma, FFT density, call", PRICES..., GRADIENT)
# the Greeks of a binary option, with every back-end that differentiates these methods
add!(priced(black_scholes, Vibrato(mc, GAUSS_LEGENDRE), binary), "BlackScholes, Gauss-Legendre, binary", "price", GRADIENT, SECOND, "Mooncake gradient", "Enzyme gradient")
add!(priced(heston, Vibrato(mc, GAUSS_LEGENDRE), binary), "Heston, Gauss-Legendre, binary", GRADIENT, "Mooncake gradient")
add!(priced(kou, VibratoSaltando(mc, GAUSS_LEGENDRE), binary), "Kou saltando, Gauss-Legendre, binary", GRADIENT, "Mooncake gradient")
add!(priced(black_scholes, PureLRM(mc, GAUSS_LEGENDRE), binary), "BlackScholes, PureLRM, binary", "price", GRADIENT, "Zygote gradient")
add!(priced(kou, PureLRM(mc, ANALYTIC), call), "Kou, PureLRM, call", "price")
# early exercise
const mc_american = MonteCarloConfiguration(5_000, 20)
for (model_name, model, rule, tasks) in (("BlackScholes", black_scholes, GAUSS_LEGENDRE, (PRICES..., SECOND)), ("Heston", heston, GAUSS_LEGENDRE, ("price", GRADIENT)), ("Kou", kou, ANALYTIC, ("price", GRADIENT)))
    add!(priced(model, Vibrato(mc_american, rule), put), "$model_name, American put", tasks...)
end
