# The benchmark suite: `SUITE[case][number type]`, every pricer by inner rule and payoff, with the public API only. AirspeedVelocity.jl
# compares it with master on every pull request (Benchmark.yml). The number types: prices in Float64 and Float32, the
# gradient in (S0, σ, r) with ForwardDiff, the second derivative in S0 with hyper dual numbers.
using BenchmarkTools, VibratoMonteCarlo, FinancialMonteCarlo, ForwardDiff, HyperDualNumbers
const FMC = FinancialMonteCarlo
const VMC = VibratoMonteCarlo
# half a second per benchmark, set before the suite is built: each benchmark copies the parameters when it is created
BenchmarkTools.DEFAULT_PARAMETERS.seconds = 0.5

const SUITE = BenchmarkGroup()

# price(S0, σ, r, F): the constants of the case in the type F
function add_case!(name, price)
    x = [100.0, 0.2, 0.02]
    SUITE[name]["Float64"] = @benchmarkable $price(100.0, 0.2, 0.02, Float64)
    SUITE[name]["Float32"] = @benchmarkable $price(100.0f0, 0.2f0, 0.02f0, Float32)
    SUITE[name]["ForwardDiff gradient"] = @benchmarkable ForwardDiff.gradient(v -> sum($price(v[1], v[2], v[3], Float64)), $x)
    SUITE[name]["second derivative, HyperDualNumbers"] = @benchmarkable $price(hyper(100.0, 1.0, 1.0, 0.0), 0.2, 0.02, Float64)
    return nothing
end
priced(model, method, payoff) = (S0, σ, r, F) -> pricer(model(σ, F), Underlying(S0, F(0.01)), ZeroRate(r), method, payoff(F))

call(F) = EuropeanOption(F(1), F(105))
smile(F) = FMC.EuropeanOptionSmile(F(1), collect(F, 80:5:120), fill(true, 9))
put(F) = AmericanOption(F(1), F(105), false)
const PAYOFFS = ("call" => call, "smile of 9" => smile)

black_scholes(σ, F) = BlackScholesProcess(σ)
heston(σ, F) = HestonProcess(F(0.3), σ, F(0), F(2), F(-0.5), F(0.04))
kou(σ, F) = KouProcess(σ, F(3), F(0.4), F(20), F(25))
variance_gamma(σ, F) = VarianceGammaProcess(σ, F(-0.1), F(0.2))

const GAUSS_LEGENDRE, ANALYTIC = VibratoMonteCarloGaussLegendre(), VibratoMonteCarloAnalytic(50, -7.0, 7.0)
const STANDARD, STRATIFIED = VibratoMonteCarloStandard(20), VMC.VibratoMonteCarloStratified(32)
const mc = MonteCarloConfiguration(20_000, 10)

# the Gaussian inner rules
for (rule_name, rule) in ("Gauss-Legendre" => GAUSS_LEGENDRE, "Analytic 50" => ANALYTIC, "Gauss-Hermite 200" => VMC.VibratoMonteCarloGaussHermite(200), "Standard 20" => STANDARD, "Stratified 32" => STRATIFIED), (payoff_name, payoff) in PAYOFFS
    add_case!("BlackScholes, $rule_name, $payoff_name", priced(black_scholes, Vibrato(mc, rule), payoff))
end
# many samples per path: the blocks of paths are shorter
for (payoff_name, payoff) in PAYOFFS
    add_case!("BlackScholes, Standard 2000, $payoff_name", priced(black_scholes, Vibrato(MonteCarloConfiguration(2_000, 10), VibratoMonteCarloStandard(2000)), payoff))
end
for (rule_name, rule) in ("Gauss-Legendre" => GAUSS_LEGENDRE, "Analytic 50" => ANALYTIC), (payoff_name, payoff) in PAYOFFS
    add_case!("Heston, $rule_name, $payoff_name", priced(heston, Vibrato(mc, rule), payoff))
end
# jumps, and the closed forms of the inner integral
for (rule_name, rule) in ("Gauss-Legendre" => GAUSS_LEGENDRE, "Standard 20" => STANDARD), (payoff_name, payoff) in PAYOFFS
    add_case!("Kou saltando, $rule_name, $payoff_name", priced(kou, VibratoSaltando(mc, rule), payoff))
end
add_case!("Kou saltando, closed form, call", priced(kou, VMC.ConditionalSaltando(mc), call))
add_case!("BlackScholes, closed form, call", priced(black_scholes, VMC.Conditional(mc), call))
add_case!("VarianceGamma saltando, closed form, call", priced(variance_gamma, VMC.ConditionalSaltando(mc), call))
# the density of the last step by FFT, and the likelihood ratio on the paths
for (model_name, model) in ("Kou" => kou, "VarianceGamma" => variance_gamma), (payoff_name, payoff) in PAYOFFS
    add_case!("$model_name, FFT density, $payoff_name", priced(model, Vibrato(mc, ANALYTIC), payoff))
end
add_case!("Kou, PureLRM, call", priced(kou, PureLRM(mc, ANALYTIC), call))
add_case!("BlackScholes, PureLRM, call", priced(black_scholes, PureLRM(mc, GAUSS_LEGENDRE), call))
# early exercise
const mc_american = MonteCarloConfiguration(5_000, 20)
for (model_name, model, rule) in (("BlackScholes", black_scholes, GAUSS_LEGENDRE), ("Heston", heston, GAUSS_LEGENDRE), ("Kou", kou, ANALYTIC))
    add_case!("$model_name, American put", priced(model, Vibrato(mc_american, rule), put))
end
