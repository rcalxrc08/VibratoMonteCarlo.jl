# Smiles, errors and American options

These calls are those of FinancialMonteCarlo.jl, with a method of this package. The examples use HyperDualNumbers, which gives a price, its delta and its gamma at once:

```@example usage
using FinancialMonteCarlo, VibratoMonteCarlo, HyperDualNumbers
model, rate = BlackScholesProcess(0.2), ZeroRate(0.02)
und = Underlying(Hyper(100.0, 1.0, 1.0, 0.0), 0.01)
mc = MonteCarloConfiguration(50_000, 10; sampling = AntitheticMC())
method = Vibrato(mc, VibratoMonteCarloGaussLegendre())
greeks(p) = (price = p.value, delta = p.epsilon1, gamma = p.epsilon12)
nothing # hide
```

## Smiles

Many strikes with one maturity use the same paths:

```@example usage
smile = EuropeanOptionSmile(1.0, [90.0, 100.0, 110.0], [false, true, true])
greeks.(pricer(model, und, rate, method, smile))
```

[`BinaryEuropeanOptionSmile`](https://rcalxrc08.github.io/FinancialMonteCarlo.jl/manual/payoffs/#Smiles-and-surfaces) does the same for binary options.

## The error of a price

`confinter` and `variance` work for European options and smiles, with plain numbers as inputs:

```@example usage
option = BinaryEuropeanOption(1.0, 105.0)
plain = Underlying(100.0, 0.01)
confinter(model, plain, rate, method, option)
```

The interval contains the noise of the paths. It does not contain the error of the time steps of Heston, nor that of the integral, and with `SobolMC` it is not an error estimate. For the error of a Greek, compute it with a few values of `seed` in the configuration, and look at how it changes.

`PureLRM`, which has no paths, and American options give an error message.

## American options

The option can be exercised at each time step. The decision comes from a regression on the paths, and the last step before each date is integrated:

```@example usage
put = AmericanOption(1.0, 100.0, false)
few_dates = Vibrato(MonteCarloConfiguration(20_000, 10), VibratoMonteCarloGaussLegendre())
greeks(pricer(model, und, rate, few_dates, put))
```

In Black–Scholes the price, the delta and the gamma are right for the strategy that the regression found.

!!! warning "In the other models the gamma of an American option is too low"
    In Heston and in the models with jumps the exercise decisions do not move with the spot. Price and delta are accurate. The gamma misses the effect of the exercise boundary.

[American options](american.md) explains why. A Lévy model needs `VibratoMonteCarloAnalytic()` as the rule.

## Many parameters, one contract

A calibration prices the same contracts many times. The plans of FinancialMonteCarlo.jl take these methods:

```@example usage
plan = init(method, model, plain, rate)
moved = with_market(plan, und, rate)
greeks(solve(moved, option))
```

`with_model` changes the parameters. A plan of these methods takes the same time as `pricer`.
