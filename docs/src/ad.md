# Choose a differentiation package

Put the numbers of a differentiation package in the spot, the rate, the parameters of the model or the maturity, and the price has the derivatives. Which package depends on what you need:

- **A delta and a gamma**: HyperDualNumbers, or ForwardDiff twice
- **Several inputs, or a matrix of second derivatives**: ForwardDiff
- **One input, to a high order**: TaylorSeries
- **Many inputs**: Enzyme, or Mooncake in reverse mode
- **On a GPU**: [HyperDualNumbers or ForwardDiff](gpu.md)

Start with ForwardDiff. DualNumbers and ReverseDiff work too.

## ForwardDiff

The second derivatives of a binary option in the spot and the volatility:

```@example ad
using VibratoMonteCarlo, FinancialMonteCarlo, ForwardDiff

mc = MonteCarloConfiguration(20_000, 10; sampling = AntitheticMC())
vibrato = Vibrato(mc, VibratoMonteCarloGaussLegendre())
binary, rate = BinaryEuropeanOption(1.0, 100.0), ZeroRate(0.02)
price(x) = pricer(BlackScholesProcess(x[2]), Underlying(x[1], 0.0), rate, vibrato, binary)
ForwardDiff.hessian(price, [100.0, 0.2])
```

## HyperDualNumbers

`Hyper(x, 1.0, 1.0, 0.0)` is an input with both derivatives one. The result has the first derivative in `epsilon1` and the second in `epsilon12`:

```@example ad
using HyperDualNumbers
p = price([Hyper(100.0, 1.0, 1.0, 0.0), 0.2])
p.value, p.epsilon1, p.epsilon12
```

## TaylorSeries

`Taylor1` gives every derivative up to an order, here four, in one call:

```@example ad
using TaylorSeries
S = Taylor1([100.0, 1.0], 4)   # the spot plus t, up to t⁴
method = PureLRM(mc, VibratoMonteCarloGaussLegendre())
p = pricer(BlackScholesProcess(0.2), Underlying(S, 0.0), rate, method, EuropeanOption(1.0, 100.0))
[factorial(k) * p[k] for k = 0:4]   # the price, then its four derivatives
```

## Enzyme

```julia
using Enzyme
mode = Enzyme.set_runtime_activity(Enzyme.Reverse)
Enzyme.gradient(mode, Enzyme.Const(price), [100.0, 0.2])[1]
```

It does not work for Variance Gamma and Normal Inverse Gaussian when the law of the last step comes from a Fourier method, that is with `Vibrato` and with American options. `VibratoSaltando` works.

## Mooncake

```julia
using Mooncake
cache = Mooncake.prepare_gradient_cache(price, [100.0, 0.2])   # minutes, once
value, (_, gradient) = Mooncake.value_and_gradient!!(cache, price, [100.0, 0.2])
```

For second derivatives call `Mooncake.prepare_hessian_cache` and `Mooncake.value_gradient_and_hessian!!`. The function `hessian` of DifferentiationInterface fails on methods that simulate paths.

`Vibrato` with a Lévy model works only in forward mode, with `Mooncake.Config(enable_nfwd = false)`.

## Zygote

Zygote does not support code that changes arrays, which a simulation needs. It differentiates `PureLRM` only, and you get an error that says so for the other methods.

## How the derivatives get in

The payoff is never differentiated. The points of the last integral are built from the values of the inputs, and the derivatives enter through the density of the last step. [Why automatic differentiation works](vibrato.md#Why-automatic-differentiation-works) has the formula.
