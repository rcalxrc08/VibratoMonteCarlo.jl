```@raw html
<div class="fc-hero fc-hero-wide">
<div class="fc-hero-text">
```

# Greeks from a simulation, without the noise

```@raw html
<p class="fc-lede">A simulated price has poor derivatives: those of a binary option are zero, and a gamma is noise. VibratoMonteCarlo.jl changes one argument of the simulation and makes them right, for every order, for Black–Scholes, Heston and models with jumps.</p>
<nav class="fc-cta" aria-label="Start here">
<a class="fc-btn fc-btn-primary" href="tutorial/">Read the tutorial</a>
<a class="fc-btn" href="https://github.com/rcalxrc08/VibratoMonteCarlo.jl">View the source on GitHub</a>
</nav>
</div>
<div class="fc-pair">
<div class="fc-pair-code">
```

```@example home
using FinancialMonteCarlo, VibratoMonteCarlo
using HyperDualNumbers

# an option that pays 1 if the spot ends above 100
option = BinaryEuropeanOption(1.0, 100.0)
model, rate = BlackScholesProcess(0.2), ZeroRate(0.02)

# the same 10,000 paths for both methods
mc = MonteCarloConfiguration(10_000, 10)
vibrato = Vibrato(mc, VibratoMonteCarloGaussLegendre())
price(S, method) =
    pricer(model, Underlying(S, 0.01), rate, method, option)

# the gamma from two derivatives of the price
gamma(S) = price(Hyper(S, 1.0, 1.0, 0.0), vibrato).epsilon12

# the gamma from three plain simulations
usual(S) =
    price(S + 1, mc) - 2 * price(S, mc) + price(S - 1, mc)

spots = 70.0:2.0:130.0
gammas, usual_gammas = gamma.(spots), usual.(spots)
extrema(gammas)
```

```@raw html
</div>
<figure class="fc-pair-figure">
<img src="assets/figures/hero-dark.svg" width="960" height="720" alt="The gamma of a binary option by spot. The values from plain simulations are scattered over the whole picture. Those of Vibrato follow the exact curve.">
<img src="assets/figures/hero-light.svg" width="960" height="720" alt="The gamma of a binary option by spot. The values from plain simulations are scattered over the whole picture. Those of Vibrato follow the exact curve.">
<figcaption>The gamma of the same option, from the same paths. <span class="fc-key"><i class="fc-dot is-down"></i>Vibrato</span> <span class="fc-key"><i class="fc-dot is-up"></i>three plain simulations</span> <span class="fc-key">line: the exact value</span></figcaption>
</figure>
</div>
</div>
```

The code on this page runs each time the site is built, and the picture shows its result.

## Install

You need Julia 1.11 or later. The package is in a registry of its own, which you add once. Type `]` in the Julia prompt, then:

```julia-repl
pkg> registry add https://github.com/rcalxrc08/LocalRegistry.git
pkg> add VibratoMonteCarlo FinancialMonteCarlo HyperDualNumbers
```

## What it does

### The derivatives are right, for any payoff

A derivative along a path does not see that the path crosses the strike. Vibrato stops each path one step before the end, and averages the payoff over the last step. That average is smooth, so it has all its derivatives. Here are value, delta and gamma of the binary option in the Heston model, next to those of a Fourier method, which has no paths:

```@example home
using FinancialFFT
heston = HestonProcess(0.3, 0.2, 0.0, 1.5, -0.7, 0.04)
und = Underlying(Hyper(100.0, 1.0, 1.0, 0.0), 0.01)
numbers(p) = [p.value, p.epsilon1, p.epsilon12]

paths = MonteCarloConfiguration(50_000, 50; sampling = AntitheticMC())
inner = VibratoMonteCarloGaussLegendre()
function compare(model, method)
    simulated = pricer(model, und, rate, method, option)
    fourier = pricer(model, und, rate, CosMethod(1e-8), option)
    return [numbers(simulated) numbers(fourier)]
end
compare(heston, Vibrato(paths, inner))
```

The differences are the noise of the paths and the error of the 50 time steps.

### Models with jumps have a method of their own

[`VibratoSaltando`](@ref) stops each path at its last jump, after which the model is a Black–Scholes model. For Variance Gamma and Normal Inverse Gaussian it needs no time steps at all:

```@example home
kou = KouProcess(0.2, 1.0, 0.4, 10.0, 8.0)
compare(kou, VibratoSaltando(paths, inner))
```

It is an original method of the author, Nicola Scaramuzzino, from his Master Thesis of 2017. [Conditioning: Vibrato and Vibrato Saltando](vibrato.md#Vibrato-Saltando-Montecarlo) has the theorem and its proof.

### American options too

`Vibrato` also integrates over each exercise date. In Black–Scholes the gamma of an American put contains the effect of the exercise boundary, which the usual method misses:

```@example home
put = AmericanOption(1.0, 100.0, false)
numbers(pricer(model, und, rate, Vibrato(mc, inner), put))
```

[Smiles, errors and American options](usage.md#American-options) says what you can trust in the other models.

## The Spectral Theorem

In Black–Scholes, every sensitivity of order ``n`` of a European option is a combination of the prices of ``2n + 1`` contracts, and the coefficients do not depend on the payoff. It is an original result of the author, of 2024. Its dual, in frequency space, holds for every model with a characteristic exponent. [The Spectral Theorem](spectral.md) has the statement, the proof, and what it says on the methods of this package and of FinancialFFT.jl.

## Is it for you?

It is, if you simulate prices of these contracts and need their Greeks:

- European and binary options, one or a whole smile
- American options, exercised at the time steps

It is not the package for barrier, Asian and other options on the path. For European options in these models, [FinancialFFT.jl](https://rcalxrc08.github.io/FinancialFFT.jl/) is faster and has no noise: use this package when you need a simulation anyway, or to check one. The models, the contracts and the paths come from [FinancialMonteCarlo.jl](https://rcalxrc08.github.io/FinancialMonteCarlo.jl/).

Some derivatives are not available, such as those in the intensity of the jumps of Kou and Merton. [Choose a method](methods.md#What-each-method-cannot-do) has the list.

## Where to go next

- New to the package: the [tutorial](tutorial.md)
- With a model in mind: [Choose a method](methods.md)
- To know why it works: [Pathwise and likelihood ratio methods](lrm.md), and the pages after it
