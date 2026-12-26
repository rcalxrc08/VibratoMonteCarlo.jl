# VibratoMonteCarlo.jl <img src="etc/logo.png" width="40">  

[![](https://img.shields.io/badge/docs-stable-blue.svg)](https://rcalxrc08.github.io/VibratoMonteCarlo.jl/)
[![CI](https://github.com/rcalxrc08/VibratoMonteCarlo.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/rcalxrc08/VibratoMonteCarlo.jl/actions/workflows/CI.yml)
[![codecov](https://codecov.io/gh/rcalxrc08/VibratoMonteCarlo.jl/branch/master/graph/badge.svg)](https://codecov.io/gh/rcalxrc08/VibratoMonteCarlo.jl)

Vibrato Monte Carlo in Julia: smooth, differentiable Monte Carlo Greeks of any order for equity options, where plain Monte Carlo prices are not differentiable.

This package is built on top of [FinancialMonteCarlo.jl](https://github.com/rcalxrc08/FinancialMonteCarlo.jl) and [FinancialFFT.jl](https://github.com/rcalxrc08/FinancialFFT.jl).
The estimators of a standard Monte Carlo are not differentiable where the payoff is not, so automatic differentiation of a discontinuous payoff, or to second order, gives wrong sensitivities.
The aim of this package is to compute sensitivities of any order, for various types of payoffs, with Monte Carlo methods.
The [documentation](https://rcalxrc08.github.io/VibratoMonteCarlo.jl/) has the theory of the methods, examples and the API. Its [Spectral Theorem](https://rcalxrc08.github.io/VibratoMonteCarlo.jl/spectral/) page shows that in Black and Scholes every sensitivity of order n is a payoff independent combination of at most 2n + 1 prices, and how its dual in frequency space links this package to FinancialFFT.jl.
It currently contains the following capabilities:

- Support for the following Single Name Models:
    - Black Scholes
    - Heston
    - Kou
    - Merton
    - Normal Inverse Gaussian
    - Variance Gamma
- Support for the following payoffs:
    - European Options
    - Binary European Options
    - Smiles of European and Binary European Options (one maturity, many strikes)
    - American Options (exercise at the time steps, Longstaff-Schwartz policy)
- Support for the following pricing methods, passed to FinancialMonteCarlo's `pricer(model, underlying, zero_rate, method, payoff)` (as FinancialFFT's `LewisMethod`):
    - `PureLRM(mc, vb_mc)`: likelihood ratio method on the density at maturity (Gaussian or from the FFT).
    - `Vibrato(mc, vb_mc)`: vibrato montecarlo method, for Black Scholes, Heston and any Levy process (FFT density of the last step).
    - `VibratoSaltando(mc, vb_mc)`: vibrato conditioned on the last jump time (Kou, Merton) or on the subordinator (Variance Gamma, Normal Inverse Gaussian, with derivatives over `κ` and `T` too); exact for any number of steps.
    - `Vibrato` on American options: vibrato over every exercise date in Black Scholes, frozen exercise decisions for Levy and Heston.
- Support for the following integration methods of the last step:
    - `VibratoMonteCarloGaussLegendre`: Gauss-Legendre split at the strikes, the most accurate.
    - `VibratoMonteCarloAnalytic`: quadrature on a uniform grid.
    - `VibratoMonteCarloStandard`: montecarlo (standard, antithetic, sobol).
- Support for the following automatic differentiation backends:
	- [DualNumbers.jl](https://github.com/JuliaDiff/DualNumbers.jl)
	- [HyperDualNumbers.jl](https://github.com/JuliaDiff/HyperDualNumbers.jl)
	- [ForwardDiff.jl](https://github.com/JuliaDiff/ForwardDiff.jl) (nested too, e.g. `ForwardDiff.hessian`)
	- [ReverseDiff.jl](https://github.com/JuliaDiff/ReverseDiff.jl)
	- [TaylorSeries.jl](https://github.com/JuliaDiff/TaylorSeries.jl)
	- [Mooncake.jl](https://github.com/chalk-lab/Mooncake.jl) (on the plain `Float64` call)
	- [Enzyme.jl](https://github.com/EnzymeAD/Enzyme.jl) (on the plain `Float64` call)
	- [Zygote.jl](https://github.com/FluxML/Zygote.jl) (`PureLRM` only)
- GPU support with `CudaMode` of FinancialMonteCarlo (`using CUDA`), for hyper duals and ForwardDiff.

The estimators are $C^{\infty}$ in the parameters, unlike those of a standard Monte Carlo.
## How to Install
The package is in a custom registry, added once. To install it type on the Julia REPL the following:
```julia
] registry add https://github.com/rcalxrc08/LocalRegistry.git
] add VibratoMonteCarlo
```
## How to Test
After the installation, to test the package type on the Julia REPL the following:
```julia
] test VibratoMonteCarlo
```
## Hello World: Pricing European Call Option in Black Scholes Model
The following example ([examples/hello_world.jl](examples/hello_world.jl)) shows how to price a european call option with underlying varying according to the Black Scholes Model, given the volatility, and its delta:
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
D = 90.0;
#Define VibratoMonteCarlo Parameters
Nsim = 10000;
Nstep = 30;
#Define Model Parameters
σ = 0.2;
#Build the Structs
A = 600.0;
N = 18;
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

With FinancialMonteCarlo and DualNumbers installed, run it with:
```julia
using VibratoMonteCarlo
include(joinpath(pkgdir(VibratoMonteCarlo), "examples", "hello_world.jl"))
```