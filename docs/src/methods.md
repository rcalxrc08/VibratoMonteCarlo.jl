```@raw html
<div class="fc-page-head">
<p class="fc-kicker"><span>Guide 01</span> Estimators and inner integrations</p>
```

# Methods

Every estimator is a method struct passed to `pricer`, in the place of the `MonteCarloConfiguration` of
FinancialMonteCarlo.jl. It holds the configuration of the outer simulation and, where there is one, the inner
integration of the last step:

```@raw html
<div class="fc-meta"><span>Vibrato</span><span>VibratoSaltando</span><span>PureLRM</span><span class="is-live">computed at build time</span></div>
<nav class="fc-toc">
<a href="#Inner-integrations"><b>01</b>Inner integrations</a>
<a href="#Choosing-a-method"><b>02</b>Choosing a method</a>
<a href="#Smiles"><b>03</b>Smiles</a>
<a href="#Error-estimates"><b>04</b>Error estimates</a>
<a href="#Plans"><b>05</b>Plans</a>
<a href="#American-options"><b>06</b>American options</a>
<a href="#Limits"><b>07</b>Limits</a>
</nav>
</div>
```

| Method | Constructor | Conditions on | Models |
|:--|:--|:--|:--|
| [`Vibrato`](@ref) | `Vibrato(mc, vb_mc)` | the path up to the last time step | Black and Scholes, Heston, Lévy processes (FFT density) |
| [`VibratoSaltando`](@ref) | `VibratoSaltando(mc, vb_mc)` | the jumps (Kou, Merton) or the subordinator ``G_T`` (VG, NIG) | Kou, Merton, Variance Gamma, Normal Inverse Gaussian |
| [`PureLRM`](@ref) | `PureLRM(mc, vb_mc)` | nothing: the density at maturity | Black and Scholes, Lévy processes and Heston (FFT density) |
| [`VibratoMonteCarlo.Conditional`](@ref) | `VibratoMonteCarlo.Conditional(mc)` | as `Vibrato`, closed form inner price | Black and Scholes |
| [`VibratoMonteCarlo.ConditionalSaltando`](@ref) | `VibratoMonteCarlo.ConditionalSaltando(mc)` | as `VibratoSaltando`, closed form inner price | Kou, Merton, Variance Gamma, Normal Inverse Gaussian |

`Vibrato` prices American options too, when the payoff is an `AmericanOption` or a `BinaryAmericanOption`, see
[American options](american.md). The two conditional methods are not exported: they are the exact inner integration limit
of `Vibrato` and `VibratoSaltando` on the same paths, mostly test oracles, and only price European and binary options.

All of them agree with the closed formula of Black and Scholes, here for a binary call and its delta:

```@example methods
using VibratoMonteCarlo, FinancialMonteCarlo, FinancialToolbox, HyperDualNumbers

S0 = hyper(100.0, 1.0, 1.0, 0.0)
K, r, d, T, σ = 105.0, 0.02, 0.01, 1.0, 0.2
model = BlackScholesProcess(σ)
und = Underlying(S0, d) # spot and dividends, passed next to the model
zero_rate = ZeroRate(r)
option = BinaryEuropeanOption(T, K)
mc = MonteCarloConfiguration(50_000, 10; sampling = FinancialMonteCarlo.AntitheticMC())
exact = blsbin(S0, K, r, T, σ, d)

methods = [Vibrato(mc, VibratoMonteCarloGaussLegendre()), PureLRM(mc, VibratoMonteCarloGaussLegendre()), VibratoMonteCarlo.Conditional(mc)]
errors(price) = (value = price.value - exact.value, delta = price.epsilon1 - exact.epsilon1, gamma = price.epsilon12 - exact.epsilon12)
[nameof(typeof(method)) => errors(pricer(model, und, zero_rate, method, option)) for method in methods]
```

`PureLRM` on Black and Scholes is one integral against the density at maturity: with Gauss-Legendre it is exact up to
the quadrature error (rounding with 48 nodes), and the Monte Carlo configuration only provides the seed.

## Inner integrations

The inner expectation of every method but the conditional ones is an integral of the payoff against a density, on the
standardized variable of the last step. The integration is the second argument of the method:

| Inner integration | Constructor | Nodes | Laws |
|:--|:--|:--|:--|
| [`VibratoMonteCarloGaussLegendre`](@ref) | `VibratoMonteCarloGaussLegendre(Npoints = 32)` | Gauss-Legendre on ``[-8.5, 8.5 + σ]`` standard deviations, split at the strikes, `Npoints` per piece | Gaussian |
| [`VibratoMonteCarloAnalytic`](@ref) | `VibratoMonteCarloAnalytic(Npoints = 200, x_min = -7.0, x_max = 7.0)` | uniform grid on ``[x_{min}, x_{max}]`` standard deviations | Gaussian and FFT density |
| [`VibratoMonteCarloStandard`](@ref) | `VibratoMonteCarloStandard(Nsim_lrm = 200)` | Monte Carlo samples, new for every path: plain, antithetic or Sobol, as the `MonteCarloConfiguration` | Gaussian |
| [`VibratoMonteCarlo.VibratoMonteCarloStratified`](@ref) (experimental) | `VibratoMonteCarlo.VibratoMonteCarloStratified(Nsim_lrm = 32, alpha = 0.5)` | one antithetic pair per stratum of the normal, new for every path, strata placed by the size of the scores | Gaussian, CPU |

The payoff has a kink (a call) or a jump (a binary) at the strike. Split at the strike, every piece of the Gauss-Legendre
rule has a smooth integrand and converges exponentially; across the jump, Gauss-Hermite, a uniform grid and Monte Carlo
converge slowly:

![Relative error of the gamma of a binary call against the number of nodes of one inner integral](assets/figures/quadrature-light.svg)![Relative error of the gamma of a binary call against the number of nodes of one inner integral](assets/figures/quadrature-dark.svg)

Gauss-Legendre is therefore the default choice on Gaussian laws. The FFT density of the Lévy processes, through
`Vibrato`, `PureLRM` and American options, and of Heston through `PureLRM`, needs `VibratoMonteCarloAnalytic`: it comes
from `FFTDensityInverter` of [FinancialFFT.jl](https://github.com/rcalxrc08/FinancialFFT.jl), evaluated by
`FinancialFFT.density_values` at all the nodes of a path in one call. Its trapezoid is not split at the strike, so a
binary payoff converges only linearly in the node spacing (2-3% on the value of a binary with the 200 default nodes on
Kou and Heston, ten times less with 2000), and derivatives that live in the tails of the density, as the one over the
vol of vol of Heston, need wider bounds than ±7 standard deviations (±10 for 1e-6).

## Choosing a method

- On Black and Scholes and Heston, `Vibrato` with `VibratoMonteCarloGaussLegendre`. On Black and Scholes `PureLRM` is
  exact and needs no simulation.
- On Kou and Merton, `VibratoSaltando`: the last step is exact and at least one time step long. It does not differentiate
  over the jump intensity ``\lambda`` or the maturity ``T``: it warns.
- On Variance Gamma and Normal Inverse Gaussian, `VibratoSaltando`: conditioned on the subordinator, it is exact for any
  `Nstep`, and it differentiates over ``\kappa`` and ``T`` too. The FFT `Vibrato` needs a smooth density of the last
  step, which the Variance Gamma density is only for ``dt / \kappa \gtrsim 2.5``:

![Relative error of the gamma of a Variance Gamma call against the length of the last step](assets/figures/variance_gamma-light.svg)![Relative error of the gamma of a Variance Gamma call against the length of the last step](assets/figures/variance_gamma-dark.svg)

On Kou and Merton, `VibratoSaltando` with `SobolMC` or `AntitheticMC` applies them to the jumps as well: each path
takes a fixed number of uniforms, the number of jumps and their sizes by inversion of their laws, the times as sorted
uniforms (a path with more jumps than the cap, at probability ``10^{-9}``, draws them from the generator). Sobol uses
the coordinates after those of the diffusion, antithetic pairs the reflected uniforms. FinancialMonteCarlo's own paths
of Kou and Merton still draw their jumps from the generator
([FinancialMonteCarlo.jl#34](https://github.com/rcalxrc08/FinancialMonteCarlo.jl/issues/34)). On Variance Gamma and
Normal Inverse Gaussian both apply to ``G_T``, drawn by inversion.

## Smiles

A smile of strikes with one maturity is priced on the same paths, with one price per strike:

```@example methods
smile = FinancialMonteCarlo.EuropeanOptionSmile(T, [90.0, 100.0, 110.0], [false, true, true])
prices = pricer(model, und, zero_rate, Vibrato(mc, VibratoMonteCarloGaussLegendre()), smile)
[(value = p.value, delta = p.epsilon1, gamma = p.epsilon12) for p in prices]
```

## Error estimates

`variance` and `confinter` of FinancialMonteCarlo.jl take these methods too, for European options and smiles. The sample of
a path is its price given what the method conditions on:

```@example methods
flat = Underlying(100.0, d) # the error of the price: no derivatives in the inputs
vibrato = Vibrato(mc, VibratoMonteCarloGaussLegendre())
(price = pricer(model, flat, zero_rate, vibrato, option), interval = confinter(model, flat, zero_rate, vibrato, option), exact = blsbin(100.0, K, r, T, σ, d))
```

The interval covers the Monte Carlo noise only, at 99% by default, not the error of a quadrature nor the bias of the time
steps on Heston. With `SobolMC` the points are not independent, so it is not an error estimate. `PureLRM`, which simulates
no paths, American options, and inputs that carry derivatives throw an error.

## Plans

The pricing plans of FinancialMonteCarlo.jl take these methods too: `init` sets a method up for a model and a market,
`solve` prices, `with_model` and `with_market` move the plan, with any AD number:

```@example methods
plan = init(vibrato, BlackScholesProcess(σ), flat, zero_rate)
spot(S0) = with_market(plan, Underlying(S0, d), zero_rate)
greeks = solve(spot(hyper(100.0, 1.0, 1.0, 0.0)), option)
(price = solve(plan, option), delta = greeks.epsilon1, gamma = greeks.epsilon12, higher_volatility = solve(with_model(plan, BlackScholesProcess(σ + 0.05)), option))
```

The prices and the derivatives are those of `pricer`, bit for bit, and so is the cost: a plan of these methods keeps no
paths yet.

## American options

`Vibrato` prices an option exercisable at the `Nstep` dates of the time grid, with the exercise policy of
Longstaff-Schwartz. On Black and Scholes the policy is fixed in price space and every exercise date is integrated with
the likelihood ratio method over a Brownian bridge, so that the gamma is unbiased for the policy:

```@example methods
put = AmericanOption(T, K, false)
price = pricer(model, und, zero_rate, Vibrato(MonteCarloConfiguration(20_000, 10), VibratoMonteCarloGaussLegendre()), put)
(value = price.value, delta = price.epsilon1, gamma = price.epsilon12)
```

On Lévy processes and Heston the exercise decisions are frozen when differentiating: value and delta are accurate, the
gamma misses the term of the exercise boundary and is biased low, see [American options](american.md).

## Limits

These are limits of the methods, measured against the Lewis formula, not defects:

- With `VibratoMonteCarloStandard` the gammas are noisier than with quadrature: up to about 4% at ``10^5`` paths and
  `Nstep = 300`, where values and deltas are within 2e-3.
- The bounds of `VibratoMonteCarloAnalytic` must reach far enough in the upper tail, where a call payoff is large: at ±5
  standard deviations the volga of a Variance Gamma call was 3-45% off, at ±7 (the default) it is within noise.
- `VibratoSaltando` on Variance Gamma, with ``a = T / \kappa``: the ``n``-th ``S_0`` derivative of a call at
  ``K = S_0 e^{(r - d - \psi) T}`` exists only for ``a > (n - 1) / 2``, and the estimator has finite variance only for
  ``a > n - 1``. This is the smoothness of the true price, not of the estimator.
- Derivatives over ``\kappa`` through the law of ``G_T`` are the noisiest: at ``5 \cdot 10^5`` paths the standard
  deviation of ``\partial_\kappa`` is 3% on Variance Gamma and 1.2% on NIG.
- `Vibrato` on American options on Black and Scholes has an unbiased gamma, but its variance grows with `Nstep`.
