# VibratoMonteCarloStratified against the other inner integrations at fixed global RMSE (#103), on one model:
#   julia --project=bench bench/stratified.jl [bs|heston|merton|kou|vg|nig] [S0|σ] [raw.csv]
# The inner samples are independent over the paths, so N paths with E inner evaluations have the variance
# (V_outer + V_inner(E)) / N and the cost N c(E): the time at a given RMSE is (V_outer + V_inner(E)) c(E) / RMSE², which
# gives the best E of every rule without a search over N. V_inner is measured per path against the exact inner integral
# (Gauss-Legendre split at every singular point), c(E) on complete pricer calls. A quadrature has V_inner = 0 and a bias,
# subtracted from the RMSE. The last table checks the gain on independent replications of the complete pricer.
using VibratoMonteCarlo, FinancialMonteCarlo, HyperDualNumbers, Statistics, Printf
const VMC = VibratoMonteCarlo
const Stratified = VMC.VibratoMonteCarloStratified

const model_name = Symbol(get(ARGS, 1, "bs"))
const input = Symbol(get(ARGS, 2, "S0"))
const T, r, d = 1.0, 0.02, 0.01
const S0, σ = input == :S0 ? (hyper(100.0, 1.0, 1.0, 0.0), 0.2) : (100.0, hyper(0.2, 1.0, 1.0, 0.0))
const model = (bs = BlackScholesProcess(σ), heston = HestonProcess(σ, 0.2, 0.0, 0.2, 0.2, 0.2), merton = MertonProcess(σ, 1.0, 0.03, 0.02), kou = KouProcess(σ, 1.0, 0.3, 30.0, 20.0), vg = VarianceGammaProcess(σ, -0.1, 0.1), nig = NormalInverseGaussianProcess(σ, -0.1, 0.1))[model_name]
const Nstep = model_name == :heston ? 50 : 10
const Method = model_name in (:bs, :heston) ? Vibrato : VibratoSaltando
config(N, s, seed) = MonteCarloConfiguration(N, Nstep; sampling = s, seed = seed)
price(inner, option, N, s = plain; seed = 1) = pricer(model, Underlying(S0, d), ZeroRate(r), Method(config(N, s, seed), inner), option)

# A digital window [95, 105], with and without telling Gauss-Legendre where it jumps.
struct Window{known} <: FinancialMonteCarlo.EuropeanPayoff{Float64}
    T::Float64
end
Base.broadcastable(option::Window) = Ref(option)
FinancialMonteCarlo.payout(S::Real, ::Window) = float(95 < S < 105)
VMC.singular_points(::Window{true}) = (log(95.0), log(105.0))
exact_option(option) = option
exact_option(::Window) = Window{true}(T)
const options = ("call" => EuropeanOption(T, 105.0), "binary" => BinaryEuropeanOption(T, 105.0), "window" => Window{true}(T), "window, unknown jumps" => Window{false}(T))

# The conditional mean and standard deviation of a pricer, kept by an inner integration that integrates nothing.
struct Capture <: VMC.AbstractVibrato
    law::Base.RefValue{Any}
end
VMC.init_lrm_vec(::Capture, ::Any, paths) = nothing
VMC.lrm_paths(mu, sigma, args, mcBaseData, inner::Capture) = (inner.law[] = (mu, sigma); mu)

const plain, anti, sobol = FinancialMonteCarlo.StandardMC(), FinancialMonteCarlo.AntitheticMC(), FinancialMonteCarlo.SobolMC()
const E = (2, 4, 8, 16, 32, 64, 128, 256, 512)
# rule, family, evaluations per path (per piece for Gauss-Legendre), inner integration, sampling of the inner samples
const rules = vcat([("MC", "random", n, VibratoMonteCarloStandard(n), plain) for n in E], [("antithetic", "random", n, VibratoMonteCarloStandard(n ÷ 2), anti) for n in E], [("Sobol", "random", n, VibratoMonteCarloStandard(n), sobol) for n in E],
    [("stratified $alpha", "stratified", n, Stratified(n, alpha), plain) for alpha in (0.0, 0.5, 1.0) for n in E],
    [("Gauss-Legendre", "quadrature", n, VibratoMonteCarloGaussLegendre(n), plain) for n in (4, 6, 8, 10, 12, 16, 24, 32, 48)], [("Gauss-Hermite", "quadrature", n, VMC.VibratoMonteCarloGaussHermite(n), plain) for n in (8, 16, 32, 64, 128)], [("trapezoid", "quadrature", n, VibratoMonteCarloAnalytic(n), plain) for n in (8, 16, 24, 32, 64, 128, 256)])

order(x::Hyper, q) = (x.value, x.epsilon1, x.epsilon12)[q+1]
inner_values(mu, sigma, option, inner, s; seed = 7) = (mc = MonteCarloConfiguration(2, 1; sampling = s, seed = seed); VMC.lrm_paths(mu, sigma, VMC.LRMInterfaceArguments(VMC.init_lrm_vec(inner, mc, mu), option), mc, inner))
best_time(f; n = 5) = (f(); minimum(@elapsed(f()) for _ = 1:n))

function study(option; N = 4000, repeats = 3, rel_rmse = 1e-3)
    capture = Capture(Ref{Any}(nothing))
    price(capture, EuropeanOption(T, 105.0), N)
    mu, sigma = capture.law[]
    outer = best_time(() -> price(capture, EuropeanOption(T, 105.0), N)) / N
    exact = inner_values(mu, sigma, exact_option(option), VibratoMonteCarloGaussLegendre(64), plain)
    rows = []
    for (rule, family, n, inner, s) in rules
        values = [inner_values(mu, sigma, option, inner, s; seed = seed) for seed = 1:(family == "quadrature" ? 1 : repeats)]
        # the cost of the rule on the captured law plus the outer simulation: only the inner samples use the sampling s
        cost = outer + best_time(() -> inner_values(mu, sigma, option, inner, s)) / N
        for q = 0:2
            reference = order.(exact, q)
            gap = [order.(v, q) .- reference for v in values]
            bias = family == "quadrature" ? abs(mean(gap[1])) + 2 * std(gap[1]) / sqrt(N) : 0.0
            bias < 1e-12 && (bias = 0.0)
            v_inner = family == "quadrature" ? 0.0 : mean(x -> mean(abs2, x), gap)
            margin = (rel_rmse * mean(reference))^2 - bias^2
            time_ms = margin > 0 ? 1e3 * (var(reference) + v_inner) * cost / margin : Inf
            push!(rows, (; rule, family, n, inner, q, time_ms, cost, v_outer = var(reference), v_inner, bias))
        end
    end
    return rows
end
fastest(rows, family, q) = argmin(row -> row.time_ms, filter(row -> row.family == family && row.q == q, rows))

const all_rows = [name => study(option) for (name, option) in options]
@printf("%s, derivatives in %s: ms at relative RMSE 1e-3, every rule at its best inner count\n", model_name, input)
@printf("%-24s %5s %28s %28s %28s\n", "payoff", "order", "stratified", "Standard (MC, anti, Sobol)", "quadrature")
for (name, rows) in all_rows, q = 0:2
    cells = map(family -> (b = fastest(rows, family, q); isfinite(b.time_ms) ? @sprintf("%.3g %s(%d)", b.time_ms, b.rule, b.n) : "none reaches it"), ("stratified", "random", "quadrature"))
    @printf("%-24s %5d %28s %28s %28s\n", name, q, cells...)
end
if length(ARGS) >= 3
    open(ARGS[3], "w") do io
        println(io, "model,input,payoff,order,rule,n,time_ms,cost_ns,v_outer,v_inner,bias")
        for (name, rows) in all_rows, x in rows
            println(io, join((model_name, input, replace(name, "," => ""), x.q, x.rule, x.n, x.time_ms, 1e9 * x.cost, x.v_outer, x.v_inner, x.bias), ","))
        end
    end
end

# RMSE² × time of complete prices over independent seeds, against the prediction: Sobol inner samples are only on Sobol
# outer paths in the pricer, so the check takes the plain samples of Standard.
println("\nsecond derivative, independent replications: gain of stratified on Standard with StandardMC (predicted, achieved)")
function achieved(inner, option, reference; N = 2000, seeds = 400)
    error² = mean(seed -> (order(price(inner, option, N; seed = seed), 2) - reference)^2, 1:seeds)
    return error² * best_time(() -> price(inner, option, N))
end
for ((name, rows), (_, option)) in zip(all_rows, options)
    reference = order(price(VibratoMonteCarloGaussLegendre(16), exact_option(option), 2^18, sobol), 2)
    mc = fastest(filter(row -> row.rule == "MC", rows), "random", 2)
    stratified = fastest(rows, "stratified", 2)
    @printf("%-24s %6.2f %6.2f\n", name, mc.time_ms / stratified.time_ms, achieved(mc.inner, option, reference) / achieved(stratified.inner, option, reference))
end
