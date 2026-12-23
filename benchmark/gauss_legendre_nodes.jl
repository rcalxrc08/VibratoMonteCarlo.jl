# VibratoMonteCarloGaussLegendre(n) (#106), a few minutes:
#   julia --project=benchmark benchmark/gauss_legendre_nodes.jl [raw.csv]
# The bias against 128 nodes on the same outer paths (same seed), relative to the
# result, orders 0 to 3 in S0 and in σ, with small and large σ√T. The outer paths are equal, so the difference is the
# quadrature error alone.
using VibratoMonteCarlo, FinancialMonteCarlo, TaylorSeries, Statistics, Printf
const VMC = VibratoMonteCarlo
const r, d = 0.02, 0.01
models(σ) = ("BS" => BlackScholesProcess(σ), "Heston" => HestonProcess(σ, 0.2, 0.0, 0.2, 0.2, 0.2), "Merton" => MertonProcess(σ, 1.0, 0.03, 0.02), "Kou" => KouProcess(σ, 1.0, 0.3, 30.0, 20.0), "VG" => VarianceGammaProcess(σ, -0.1, 0.1), "NIG" => NormalInverseGaussianProcess(σ, -0.1, 0.1))
struct Window <: FinancialMonteCarlo.EuropeanPayoff{Float64}
    T::Float64
end
Base.broadcastable(o::Window) = Ref(o)
FinancialMonteCarlo.payout(S::Real, ::Window) = float(95 < S < 105)
VMC.singular_points(::Window) = (log(95.0), log(105.0))
derivs(x) = [getcoeff(x, q) * factorial(q) for q = 0:3]
const nodes = (12, 16, 20, 24, 28, 32, 40, 48, 64)
rows = []
for T in (0.1, 1.0, 5.0), s0 in (0.1, 0.2, 0.5), input in (:S0, :σ), i = 1:6
    S0 = input == :S0 ? taylor_expand(identity, 100.0; order = 3) : 100.0
    σ = input == :σ ? taylor_expand(identity, s0; order = 3) : s0
    name, model = models(σ)[i]
    Method = name in ("BS", "Heston") ? Vibrato : VibratoSaltando
    steps = name == "Heston" ? 50 : 10
    for (pname, opt) in ("call" => EuropeanOption(T, 105.0), "binary" => BinaryEuropeanOption(T, 105.0), "window" => Window(T))
        price(n, N = 2000) = derivs(pricer(model, Underlying(S0, d), ZeroRate(r), Method(MonteCarloConfiguration(N, steps; seed = 7), VibratoMonteCarloGaussLegendre(n)), opt))
        ref = price(128)
        for n in nodes, (q, p_q) in zip(0:3, price(n))
            push!(rows, (; T, s0, input, name, pname, q, n, ref = ref[q+1], rel = abs(p_q - ref[q+1]) / abs(ref[q+1])))
        end
    end
end
if !isempty(ARGS)
    open(ARGS[1], "w") do io
        println(io, "T,sigma,input,model,payoff,order,n,ref,rel")
        foreach(x -> println(io, join(values(x), ",")), rows)
    end
end
# left out: the cases where 48 and 64 nodes do not agree with 128 either (Heston, orders 2 and 3)
case(x) = (x.T, x.s0, x.input, x.name, x.pname, x.q)
unsettled = Set(case(x) for x in rows if x.n in (48, 64) && !(x.rel < 1e-6))
filter!(x -> !(case(x) in unsettled), rows)
println(length(unsettled), " cases left out")
println(length(rows) ÷ length(nodes), " cases")
println("worst relative bias by order and nodes")
for q = 0:3
    @printf("order %d: ", q)
    for n in nodes
        @printf(" %d:%.1e", n, maximum(x.rel for x in rows if x.q == q && x.n == n))
    end
    println()
end
for tol in (1e-3, 1e-4, 1e-5, 1e-6), q = 0:3
    @printf("within %.0e order %d: ", tol, q)
    for n in nodes
        v = [x for x in rows if x.q == q && x.n == n]
        @printf(" %d:%d/%d", n, count(x -> x.rel < tol, v), length(v))
    end
    println()
end
println("ten worst at 24 nodes, by order")
for q = 0:3, x in first(sort([x for x in rows if x.n == 24 && x.q == q]; by = x -> -x.rel), 10)
    @printf("  order %d T=%.1f σ=%.1f d%s %-7s %-7s ref=%.3e rel=%.1e\n", q, x.T, x.s0, x.input, x.name, x.pname, x.ref, x.rel)
end
