# Tutorial: Greeks that a simulation gets wrong

You will simulate the price of a binary option, see its delta fail, and repair it. Then you will do the same in a model with jumps, and measure the error. You need the packages of the [installation](index.md#Install), and ForwardDiff.

## A delta that is zero

A binary call pays 1 if the asset ends above the strike, and nothing otherwise:

```@example tutorial
using FinancialMonteCarlo, VibratoMonteCarlo, ForwardDiff

model = BlackScholesProcess(0.2)
rate = ZeroRate(0.02)
option = BinaryEuropeanOption(1.0, 100.0)   # maturity, strike
mc = MonteCarloConfiguration(50_000, 10; sampling = AntitheticMC())

price(S) = pricer(model, Underlying(S, 0.01), rate, mc, option)
price(100.0)
```

The delta is the derivative of this function. ForwardDiff can compute it through the simulation:

```@example tutorial
ForwardDiff.derivative(price, 100.0)
```

It is zero, and it is wrong. On each path the option pays 0 or 1, and a tiny move of the spot does not change which. The true delta comes from the few paths that cross the strike.

## Repair it with one argument

`Vibrato` takes the same configuration. It simulates each path up to the step before the last, and then computes the average of the payoff over the last step, with the rule in its second argument:

```@example tutorial
vibrato = Vibrato(mc, VibratoMonteCarloGaussLegendre())
smooth_price(S) = pricer(model, Underlying(S, 0.01), rate, vibrato, option)
delta(S) = ForwardDiff.derivative(smooth_price, S)
delta(100.0)
```

Compare it with the formula of Black and Scholes:

```@example tutorial
using FinancialToolbox
formula(S) = blsbin(S, 100.0, 0.02, 1.0, 0.2, 0.01)
ForwardDiff.derivative(formula, 100.0)
```

The price is as smooth as you need, so you can differentiate again. This is the gamma, next to the exact one:

```@example tutorial
exact_delta(S) = ForwardDiff.derivative(formula, S)
ForwardDiff.derivative(delta, 100.0), ForwardDiff.derivative(exact_delta, 100.0)
```

![Delta and gamma of the binary call by spot: Vibrato follows the formula](assets/figures/binary_greeks-light.svg)![Delta and gamma of the binary call by spot: Vibrato follows the formula](assets/figures/binary_greeks-dark.svg)

## Other inputs at the same time

Write the price as a function of all the inputs you need. This is the gradient in the spot, the volatility and the rate:

```@example tutorial
all_inputs(x) =
    pricer(BlackScholesProcess(x[2]), Underlying(x[1], 0.01), ZeroRate(x[3]), vibrato, option)
ForwardDiff.gradient(all_inputs, [100.0, 0.2, 0.02])
```

## A model with jumps

In a model with jumps the last step has no simple law. [`VibratoSaltando`](@ref) stops at the last jump instead. Nothing else changes:

```@example tutorial
merton = MertonProcess(0.2, 1.0, -0.1, 0.15)
saltando = VibratoSaltando(mc, VibratoMonteCarloGaussLegendre())
with_jumps(S) = pricer(merton, Underlying(S, 0.01), rate, saltando, option)
ForwardDiff.derivative(with_jumps, 100.0)
```

A Fourier method gives the same delta without a simulation:

```@example tutorial
using FinancialFFT
exact(S) = pricer(merton, Underlying(S, 0.01), rate, CosMethod(1e-8), option)
ForwardDiff.derivative(exact, 100.0)
```

## How good is the price

`confinter` gives the interval of the price at 99%, as for a plain simulation:

```@example tutorial
confinter(model, Underlying(100.0, 0.01), rate, vibrato, option)
```

It is narrower than the one of the plain simulation, because the last step has no noise:

```@example tutorial
confinter(model, Underlying(100.0, 0.01), rate, mc, option)
```

## What to read next

- [Choose a method](methods.md) has the method for each model, and the derivatives that do not work
- [Smiles, errors and American options](usage.md) covers the other contracts
- [Choose a differentiation package](ad.md), for many inputs or high orders
- [Pathwise and likelihood ratio methods](lrm.md) explains why the first delta was zero
