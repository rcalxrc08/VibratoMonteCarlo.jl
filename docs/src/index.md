```@raw html
<div class="fc-hero">
<div class="fc-hero-text">
<p class="fc-eyebrow"><img src="assets/logo.png" alt="" width="28" height="28"> VibratoMonteCarlo.jl</p>
```

# Smooth Monte Carlo Greeks of Any Order

```@raw html
<p class="fc-lede">Likelihood ratio, Vibrato and Vibrato Saltando estimators that are smooth in every parameter, so automatic differentiation of a Monte Carlo price gives delta, gamma and beyond, even for binary and American options.</p>
<nav class="fc-cta">
<a class="fc-btn fc-btn-primary" href="#Quick-start">Get Started <span aria-hidden="true">→</span></a>
<a class="fc-btn" href="https://github.com/rcalxrc08/VibratoMonteCarlo.jl"><svg viewBox="0 0 16 16" aria-hidden="true"><path d="M8 0C3.58 0 0 3.58 0 8c0 3.54 2.29 6.53 5.47 7.59.4.07.55-.17.55-.38 0-.19-.01-.82-.01-1.49-2.01.37-2.53-.49-2.69-.94-.09-.23-.48-.94-.82-1.13-.28-.15-.68-.52-.01-.53.63-.01 1.08.58 1.23.82.72 1.21 1.87.87 2.33.66.07-.52.28-.87.51-1.07-1.78-.2-3.64-.89-3.64-3.95 0-.87.31-1.59.82-2.15-.08-.2-.36-1.02.08-2.12 0 0 .67-.21 2.2.82.64-.18 1.32-.27 2-.27.68 0 1.36.09 2 .27 1.53-1.04 2.2-.82 2.2-.82.44 1.1.16 1.92.08 2.12.51.56.82 1.27.82 2.15 0 3.07-1.87 3.75-3.65 3.95.29.25.54.73.54 1.48 0 1.07-.01 1.93-.01 2.2 0 .21.15.46.55.38A8.013 8.013 0 0016 8c0-4.42-3.58-8-8-8z"/></svg> View on GitHub</a>
</nav>
<pre class="fc-hero-code"><code><span class="k">S0</span>    = hyper(100.0, 1.0, 1.0, 0.0)       <span class="c"># differentiate twice</span>
<span class="k">price</span> = pricer(model, underlying, zero_rate, Vibrato(mc, VibratoMonteCarloGaussLegendre()), option)
<span class="k">gamma</span> = price.epsilon12</code></pre>
</div>
<figure class="fc-hero-figure">
<img src="assets/figures/hero-gamma-dark.svg" alt="Gamma of a binary call: finite differences on plain Monte Carlo, Vibrato, and the formula">
<img src="assets/figures/hero-gamma-light.svg" alt="Gamma of a binary call: finite differences on plain Monte Carlo, Vibrato, and the formula">
<figcaption>The gamma of a binary call on the same 10<sup>4</sup> paths: finite differences of plain Monte Carlo prices are noise, Vibrato follows the formula. Computed when this site was built.</figcaption>
</figure>
</div>
```

```@raw html
<div class="fc-stats"><div class="fc-stat is-amber"><div class="fc-stat-value">2n+1<span></span></div><div class="fc-stat-label">prices give every n-th order Black–Scholes sensitivity: the Spectral Theorem</div></div><div class="fc-stat is-teal"><div class="fc-stat-value">1e-14<span></span></div><div class="fc-stat-label">accuracy of the inner Gauss–Legendre integration, split at the strikes</div></div><div class="fc-stat "><div class="fc-stat-value">6<span> models</span></div><div class="fc-stat-label">Black–Scholes, Heston, Kou, Merton, Variance Gamma, NIG</div></div><div class="fc-stat "><div class="fc-stat-value">any<span> order</span></div><div class="fc-stat-label">Greeks from HyperDualNumbers, ForwardDiff (nested), TaylorSeries, Mooncake</div></div></div>
```

## Quick start

```@raw html
<p class="fc-section-lede">Every output is computed when this site is built.</p>
```

```@raw html
<div class="fc-step"><span class="fc-step-n">1</span><div><h3>Install the package</h3><p>Some dependencies are in a registry of their own.</p></div></div>
```

```julia
import Pkg
Pkg.Registry.add(Pkg.RegistrySpec(url = "https://github.com/rcalxrc08/LocalRegistry.git"))
Pkg.Registry.add("General")
Pkg.add("VibratoMonteCarlo")
```

```@raw html
<div class="fc-step"><span class="fc-step-n">2</span><div><h3>Mark the input to differentiate</h3><p>A hyper-dual spot carries delta and gamma through the price.</p></div></div>
```

```@example quickstart
using VibratoMonteCarlo, FinancialMonteCarlo, FinancialToolbox, HyperDualNumbers

S0 = hyper(100.0, 1.0, 1.0, 0.0)
K, r, d, T, σ = 100.0, 0.02, 0.01, 1.0, 0.2
model = BlackScholesProcess(σ)
und = Underlying(S0, d) # spot and dividends, passed next to the model
zero_rate = ZeroRate(r)
mc = MonteCarloConfiguration(100_000, 10; sampling = AntitheticMC())
nothing # hide
```

```@raw html
<div class="fc-step"><span class="fc-step-n">3</span><div><h3>Price with Vibrato</h3><p>Value, delta and gamma from one evaluation, against the formula of Black and Scholes.</p></div></div>
```

```@example quickstart
method = Vibrato(mc, VibratoMonteCarloGaussLegendre())
price = pricer(model, und, zero_rate, method, EuropeanOption(T, K))
exact = blsprice(S0, K, r, T, σ, d)
value_delta_gamma(p) = (p.value, p.epsilon1, p.epsilon12)
(vibrato = value_delta_gamma(price), exact = value_delta_gamma(exact))
```

```@raw html
<div class="fc-step"><span class="fc-step-n">4</span><div><h3>A binary option on a jump model</h3><p>Where the pathwise gamma is zero, with Vibrato Saltando.</p></div></div>
```

```@example quickstart
kou = KouProcess(0.2, 1.0, 0.3, 20.0, 10.0)
saltando = VibratoSaltando(mc, VibratoMonteCarloGaussLegendre())
price = pricer(kou, und, zero_rate, saltando, BinaryEuropeanOption(T, K))
(value = price.value, delta = price.epsilon1, gamma = price.epsilon12)
```

## The mathematics in short

The price of an option is ``V_0 = \mathbb{E}(\Phi(X_T))``, with ``X_T`` the logarithm of the final price. When the payoff ``\Phi`` jumps, its derivative along a path is zero and says nothing. But let ``\mathcal{F}`` be the path up to the last step, or up to
the last jump, or the random clock of the process, chosen so that what is left is Gaussian: ``X_T | \mathcal{F} \sim \mathcal{N}(\mu, s^2)``. Then

```math
V_0 = \mathbb{E}\left(\int_{\mathbb{R}} \Phi(x)\, \frac{1}{s}\, \varphi\!\left(\frac{x - \mu}{s}\right) dx\right) ,
```

and the inner integral is a smooth function of ``\mu`` and ``s``, whatever the payoff. Its derivatives of order ``n`` are integrals of the same payoff with a weight, the Bell polynomial ``B_n`` of the derivatives of the logarithm of the density ``f``:

```math
\partial^n_\theta V_0 = \mathbb{E}\left(\Phi(X_T)\, B_n(\partial_\theta \log f, \dots, \partial^n_\theta \log f)\right) .
```

The weights are never written by hand: the density is multiplied and divided by its own value, so that a dual number carries them, at any order. [Pathwise and likelihood ratio methods](lrm.md) and
[Conditioning: Vibrato and Vibrato Saltando](vibrato.md) have the theorems and their proofs. In the model of Black and Scholes the weight is a polynomial of degree ``2n``, which is [The Spectral Theorem](spectral.md).

## Original research

```@raw html
<p class="fc-section-lede">Two results in this package are original work of its author, Nicola Scaramuzzino.</p>
<div class="fc-grid fc-grid-3">
<a class="fc-card fc-card-link" href="vibrato/#Vibrato-Saltando-Montecarlo"><span class="fc-card-k is-amber">Method · Master Thesis, 2017</span><h3>Vibrato Saltando</h3><p>Condition on the time of the last jump, not on a fixed step: after it the process is a Black–Scholes diffusion, and the inner expectation is known in closed form, for any number of time steps. Extended here to Variance Gamma and NIG by conditioning on the subordinator.</p></a>
<a class="fc-card fc-card-link" href="spectral/"><span class="fc-card-k is-amber">Theorem · 2024</span><h3>The Spectral Theorem</h3><p>In Black and Scholes every sensitivity of order <i>n</i> of a European option is a linear combination of the prices of 2<i>n</i> + 1 contracts, with coefficients independent of the payoff. Its dual in frequency space holds for every model with a characteristic exponent.</p></a>
</div>
```

## Results

```@raw html
<p class="fc-section-lede">Computed with the package when this site is built.</p>
<div class="fc-tabs">
<input type="radio" name="fc-results" id="fc-results-1" checked><label for="fc-results-1">Binary Greeks</label>
<input type="radio" name="fc-results" id="fc-results-2"><label for="fc-results-2">Quadrature</label>
<input type="radio" name="fc-results" id="fc-results-3"><label for="fc-results-3">Variance Gamma</label>
<div class="fc-tab-panels">
<figure class="fc-tab-panel"><img src="assets/figures/binary_greeks-dark.svg" alt="Delta and gamma of a binary call with Vibrato against Black and Scholes"><img src="assets/figures/binary_greeks-light.svg" alt="Delta and gamma of a binary call with Vibrato against Black and Scholes"><figcaption><b>Binary Greeks.</b> Delta and gamma of a binary call by Vibrato, against the closed form.</figcaption></figure>
<figure class="fc-tab-panel"><img src="assets/figures/quadrature-dark.svg" alt="Error of the inner integration"><img src="assets/figures/quadrature-light.svg" alt="Error of the inner integration"><figcaption><b>Inner integration.</b> The error of Gauss–Legendre against the other integrations.</figcaption></figure>
<figure class="fc-tab-panel"><img src="assets/figures/variance_gamma-dark.svg" alt="Variance Gamma Greeks by Vibrato Saltando"><img src="assets/figures/variance_gamma-light.svg" alt="Variance Gamma Greeks by Vibrato Saltando"><figcaption><b>Variance Gamma.</b> Vibrato Saltando on an infinite activity process.</figcaption></figure>
</div>
</div>
```

## What it does

- [`Vibrato`](@ref) conditions on the path up to the last step and integrates the last one, for Black–Scholes, Heston and Lévy processes. The estimator is smooth for a payoff that is not, with the variance of the pathwise method.
- [`VibratoSaltando`](@ref) conditions on the jumps of Kou and Merton, or on the subordinator of Variance Gamma and Normal Inverse Gaussian, so that the inner law is exactly Gaussian for any number of steps.
- [`PureLRM`](@ref) is one integral against the density at maturity, from FinancialFFT.jl for Lévy models and Heston. With Gauss–Legendre it has no Monte Carlo error.
- **Inner integration**: Gauss–Legendre split at the strikes, a uniform grid, or Monte Carlo (standard, antithetic, Sobol).
- **American options**: `Vibrato` over every exercise date, with the policy of Longstaff and Schwartz.
- **Any AD backend**: DualNumbers, HyperDualNumbers, ForwardDiff (nested), ReverseDiff, TaylorSeries, Mooncake, Enzyme, and Zygote for `PureLRM`.
- **On the GPU** with CUDA.jl: paths, inner integration and densities.

## How it fits together

```@raw html
<p class="fc-section-lede">The method wraps the Monte Carlo configuration of FinancialMonteCarlo.jl, so moving from plain Monte Carlo to Vibrato changes one argument.</p>
<div class="fc-arch">
<ol class="fc-flow" style="--fc-steps: 6">
<li><span class="fc-node-k">01</span><b>Model</b><span><code>BlackScholesProcess</code>, <code>KouProcess</code>, …</span></li>
<li><span class="fc-node-k">02</span><b>Outer simulation</b><span>paths up to the last step<br><code>MonteCarloConfiguration</code></span></li>
<li class="fc-core"><span class="fc-node-k">03</span><b>Conditioning</b><span><code>Vibrato</code>, <code>VibratoSaltando</code>, <code>PureLRM</code></span></li>
<li><span class="fc-node-k">04</span><b>Inner integration</b><span>Gauss–Legendre, analytic, Monte Carlo</span></li>
<li><span class="fc-node-k">05</span><b>Smooth estimator</b><span>a price that is C<sup>∞</sup> in the inputs</span></li>
<li class="fc-out"><span class="fc-node-k">06</span><b>Greeks</b><span>any order, by AD</span></li>
</ol>
</div>
```

## The ecosystem

The package adds methods to the `pricer` of [FinancialMonteCarlo.jl](https://github.com/rcalxrc08/FinancialMonteCarlo.jl),
as [FinancialFFT.jl](https://github.com/rcalxrc08/FinancialFFT.jl) does, and takes the densities of the Lévy processes
from FinancialFFT.jl. The implementation is based on the Master Thesis of Nicola Scaramuzzino [scaramuzzino2017](@cite)
and its subsequent development. Tests: `] test VibratoMonteCarlo`; the GPU tests run with
`julia --project=test/cuda -e 'import Pkg; Pkg.instantiate(); include("test/cuda/runtests.jl")'`. More projects at
[rcalxrc08.github.io](https://rcalxrc08.github.io/).

```@raw html
<div class="fc-next">
<a href="methods/"><b>Methods</b><span>The estimators, their inner integrations, how to choose.</span></a>
<a href="vibrato/"><b>Vibrato and Vibrato Saltando</b><span>Conditioning, with the original Saltando method.</span></a>
<a href="spectral/"><b>The Spectral Theorem</b><span>At most 2n + 1 prices for every n-th order Greek.</span></a>
<a href="api/"><b>API reference</b><span>Every exported name.</span></a>
</div>
```
