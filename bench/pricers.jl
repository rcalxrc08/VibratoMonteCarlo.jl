# Times of the pricers by inner rule, payoff and number type, to compare two versions of the package: run it in fresh
# processes, alternating the versions, and take the minimum per line over the processes (the timings of one process scatter).
#
#   julia --project=bench bench/pricers.jl [group] [out.csv]
#
# group: gaussian, samples, heston, saltando, fft, american or all. Each line of the CSV: case, number type, milliseconds. The number types:
# Float64 and Float32 prices, the gradient in (S0, σ, r) with ForwardDiff, the second derivative in S0 with hyper duals.
using VibratoMonteCarlo, FinancialMonteCarlo, ForwardDiff, HyperDualNumbers, Printf
const FMC = FinancialMonteCarlo
const VMC = VibratoMonteCarlo

group = get(ARGS, 1, "all")
rows = Tuple{String, String, Float64}[]

function best_ms(f; budget = 0.6)
    f()
    best, start = Inf, time()
    while time() - start < budget
        best = min(best, @elapsed f())
    end
    return 1000 * best
end

# price(S0, σ, r, constants in the type F)
function measure(name, price)
    x = [100.0, 0.2, 0.02]
    for (label, f) in (("Float64", () -> price(x..., Float64)), ("Float32", () -> price(100.0f0, 0.2f0, 0.02f0, Float32)), ("gradient", () -> ForwardDiff.jacobian(v -> [sum(price(v..., Float64))], x)), ("hyper", () -> price(hyper(100.0, 1.0, 1.0, 0.0), 0.2, 0.02, Float64)))
        ms = best_ms(f)
        push!(rows, (name, label, ms))
        @printf("%-34s %-9s %9.2f ms\n", name, label, ms)
    end
end

call(F) = EuropeanOption(F(1), F(105))
smile(F) = FMC.EuropeanOptionSmile(F(1), collect(F, 80:5:120), fill(true, 9))
put(F) = AmericanOption(F(1), F(105), false)
const PAYOFFS = (("call", call), ("smile of 9", smile))
const GL, AN, GH, MC20, ST32 = VibratoMonteCarloGaussLegendre(), VibratoMonteCarloAnalytic(50, -7.0, 7.0), VMC.VibratoMonteCarloGaussHermite(200), VibratoMonteCarloStandard(20), VMC.VibratoMonteCarloStratified(32)

black_scholes(σ, F) = BlackScholesProcess(σ)
heston(σ, F) = HestonProcess(F(0.3), σ, F(0), F(2), F(-0.5), F(0.04))
kou(σ, F) = KouProcess(σ, F(3), F(0.4), F(20), F(25))
variance_gamma(σ, F) = VarianceGammaProcess(σ, F(-0.1), F(0.2))

priced(model, method, payoff) = (S0, σ, r, F) -> pricer(model(σ, F), Underlying(S0, F(0.01)), ZeroRate(r), method, payoff(F))
wanted(g) = group in (g, "all")

mc = MonteCarloConfiguration(20_000, 10)
if wanted("gaussian")
    for (rule_name, rule) in (("Gauss-Legendre", GL), ("Analytic 50", AN), ("Gauss-Hermite 200", GH), ("Standard 20", MC20), ("Stratified 32", ST32)), (payoff_name, payoff) in PAYOFFS
        measure("BS $rule_name $payoff_name", priced(black_scholes, Vibrato(mc, rule), payoff))
    end
end
if wanted("samples") # many samples per path: the blocks of paths are shorter
    mc_few = MonteCarloConfiguration(2_000, 10)
    for (payoff_name, payoff) in PAYOFFS
        measure("BS Standard 2000 $payoff_name", priced(black_scholes, Vibrato(mc_few, VibratoMonteCarloStandard(2000)), payoff))
    end
end
if wanted("heston")
    for (rule_name, rule) in (("Gauss-Legendre", GL), ("Analytic 50", AN)), (payoff_name, payoff) in PAYOFFS
        measure("Heston $rule_name $payoff_name", priced(heston, Vibrato(mc, rule), payoff))
    end
end
if wanted("saltando")
    for (rule_name, rule) in (("Gauss-Legendre", GL), ("Standard 20", MC20)), (payoff_name, payoff) in PAYOFFS
        measure("Kou $rule_name $payoff_name", priced(kou, VibratoSaltando(mc, rule), payoff))
    end
    measure("Kou closed form call", priced(kou, VMC.ConditionalSaltando(mc), call))
    measure("BS closed form call", priced(black_scholes, VMC.Conditional(mc), call))
    measure("VG closed form call", priced(variance_gamma, VMC.ConditionalSaltando(mc), call))
end
if wanted("fft")
    for (model_name, model) in (("Kou", kou), ("VG", variance_gamma)), (payoff_name, payoff) in PAYOFFS
        measure("$model_name FFT $payoff_name", priced(model, Vibrato(mc, AN), payoff))
    end
    measure("Kou PureLRM call", priced(kou, PureLRM(mc, AN), call))
    measure("BS PureLRM call", priced(black_scholes, PureLRM(mc, GL), call))
end
if wanted("american")
    mc_am = MonteCarloConfiguration(5_000, 20)
    measure("BS American put", priced(black_scholes, Vibrato(mc_am, GL), put))
    measure("Heston American put", priced(heston, Vibrato(mc_am, GL), put))
    measure("Kou American put", priced(kou, Vibrato(mc_am, AN), put))
end

length(ARGS) >= 2 && open(ARGS[2], "w") do io
    println(io, "case,type,ms")
    foreach(row -> println(io, join(row, ',')), rows)
end
