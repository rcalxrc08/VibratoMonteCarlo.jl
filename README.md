# VibratoMonteCarlo.jl <img src="etc/logo.png" width="40">

[![](https://img.shields.io/badge/docs-stable-blue.svg)](https://rcalxrc08.github.io/VibratoMonteCarlo.jl/)
[![CI](https://github.com/rcalxrc08/VibratoMonteCarlo.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/rcalxrc08/VibratoMonteCarlo.jl/actions/workflows/CI.yml)
[![codecov](https://codecov.io/gh/rcalxrc08/VibratoMonteCarlo.jl/branch/master/graph/badge.svg)](https://codecov.io/gh/rcalxrc08/VibratoMonteCarlo.jl)

A simulated price has poor derivatives: those of a binary option are zero, and a gamma is noise. VibratoMonteCarlo.jl changes one argument of the simulation and makes them right, for every order, for Black–Scholes, Heston and models with jumps.

```julia
using FinancialMonteCarlo, VibratoMonteCarlo, HyperDualNumbers

model, rate = HestonProcess(0.3, 0.2, 0.0, 1.5, -0.7, 0.04), ZeroRate(0.02)
und = Underlying(Hyper(100.0, 1.0, 1.0, 0.0), 0.01)    # the spot, with two derivatives
option = BinaryEuropeanOption(1.0, 100.0)              # pays 1 if the spot ends above 100

mc = MonteCarloConfiguration(50_000, 50)               # paths, time steps
method = Vibrato(mc, VibratoMonteCarloGaussLegendre()) # in the place of `mc`
price = pricer(model, und, rate, method, option)
price.value, price.epsilon1, price.epsilon12           # price, delta, gamma
```

## Install

You need Julia 1.11 or later. The package is in a registry of its own, which you add once:

```julia-repl
pkg> registry add https://github.com/rcalxrc08/LocalRegistry.git
pkg> add VibratoMonteCarlo FinancialMonteCarlo
```

## What it does

- **Contracts:** European and binary options, smiles, and American options
- **Models:** Black–Scholes, Heston, Kou, Merton, Variance Gamma and Normal Inverse Gaussian. [Choose a method](https://rcalxrc08.github.io/VibratoMonteCarlo.jl/methods/) says which method for each, and which derivatives do not work
- **Differentiation:** ForwardDiff, HyperDualNumbers, TaylorSeries, Enzyme, Mooncake and others. [Choose a differentiation package](https://rcalxrc08.github.io/VibratoMonteCarlo.jl/ad/)
- **GPUs:** with CUDA.jl

## Original results

- **Vibrato Saltando** (2017): stop each path at its last jump, after which the final log-price is Gaussian. [The method and its proof](https://rcalxrc08.github.io/VibratoMonteCarlo.jl/vibrato/#Vibrato-Saltando-Montecarlo)
- **The Spectral Theorem** (2024): in Black–Scholes every sensitivity of order n of a European option is a combination of at most 2n + 1 prices, with coefficients that do not depend on the payoff. [The theorem and its proof](https://rcalxrc08.github.io/VibratoMonteCarlo.jl/spectral/)

The models and the paths come from [FinancialMonteCarlo.jl](https://github.com/rcalxrc08/FinancialMonteCarlo.jl). The [documentation](https://rcalxrc08.github.io/VibratoMonteCarlo.jl/) starts with a [tutorial](https://rcalxrc08.github.io/VibratoMonteCarlo.jl/tutorial/).

## A first script

[examples/hello_world.jl](examples/hello_world.jl) prices a call and its delta with the likelihood ratio method:

<!-- BEGIN examples/hello_world.jl -->
```julia
# Hello World: pricing a European call option in the Black Scholes model, with its delta.
#Import the Package
using VibratoMonteCarlo, FinancialMonteCarlo, DualNumbers;

#Define Spot Datas
S0 = dual(100.0, 1.0);
K = 100.0;
r = 0.02;
T = 1.0;
d = 0.01;
#Define VibratoMonteCarlo Parameters
Nsim = 10000;
Nstep = 30;
#Define Model Parameters
σ = 0.2;
#Build the Structs
mc = MonteCarloConfiguration(Nsim, Nstep);
zeroRate = ZeroRate(r);
underlying = Underlying(S0, d); #Underlying relative data

#Define The Option
EU_payoff = EuropeanOption(T, K)
#Define the Model
Model = BlackScholesProcess(σ);

#Price and sensitivity
@show EuPrice = pricer(Model, underlying, zeroRate, PureLRM(mc, VibratoMonteCarlo.VibratoMonteCarloAnalytic(20000, -9.0, 19.0)), EU_payoff);
```
<!-- END examples/hello_world.jl -->
