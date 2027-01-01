# Choose a method

The method depends on the model:

- **Black–Scholes**: [`PureLRM`](@ref) for a European or a binary option. It is one integral, without paths, and has no noise
- **Heston**: [`Vibrato`](@ref)
- **Kou and Merton**: [`VibratoSaltando`](@ref)
- **Variance Gamma and Normal Inverse Gaussian**: [`VibratoSaltando`](@ref), with one time step
- **An American option, in any of these models**: [`Vibrato`](@ref)

Each takes the configuration of a simulation and a rule for the integral over what is left:

```@example methods
using FinancialMonteCarlo, VibratoMonteCarlo
mc = MonteCarloConfiguration(50_000, 10; sampling = AntitheticMC())
method = Vibrato(mc, VibratoMonteCarloGaussLegendre())
model, und, rate = BlackScholesProcess(0.2), Underlying(100.0), ZeroRate(0.02)
pricer(model, und, rate, method, EuropeanOption(1.0, 100.0))
```

## Which rule for the integral

- **[`VibratoMonteCarloGaussLegendre`](@ref)`()`** in all the cases above but one. It splits the integral at the strike, where the payoff has a jump or a corner, and 32 points for each piece give almost all the digits
- **[`VibratoMonteCarloAnalytic`](@ref)`()`**, a grid of equal steps, when the law of the last step is computed by Fourier: `Vibrato` for an American option with a Lévy model, and `PureLRM` with any model but Black–Scholes
- **[`VibratoMonteCarloStandard`](@ref)`()`**, random points, only to compare with the literature. Gammas are noisier, up to about 4%

The figure has the error of one integral, the gamma of a binary call:

![Error of the gamma of a binary call against the number of points: Gauss–Legendre split at the strike reaches the last digits with few tens of points, the others stop early](assets/figures/quadrature-light.svg)![Error of the gamma of a binary call against the number of points: Gauss–Legendre split at the strike reaches the last digits with few tens of points, the others stop early](assets/figures/quadrature-dark.svg)

!!! warning "A binary option on a grid of equal steps needs many points"
    The grid of `VibratoMonteCarloAnalytic` does not stop at the strike, so the value of a binary option is off by 2 to 3% with the default 200 points. With 2,000 points the error is ten times smaller: `VibratoMonteCarloAnalytic(2_000)`.

The grid covers 7 standard deviations on each side. A derivative that depends on the far tails, such as the one in the volatility of the variance of Heston, needs more: `VibratoMonteCarloAnalytic(2_000, -10.0, 10.0)`. With 5 standard deviations the second derivative in the volatility of a Variance Gamma call was up to 45% off.

## Why not `Vibrato` for a model with jumps

`Vibrato` also takes Kou, Merton, Variance Gamma and Normal Inverse Gaussian, with a law of the last step computed by Fourier. In Variance Gamma that law is singular when the step is short, and the gamma is then wrong. `VibratoSaltando` does not use it:

![Error of the gamma of a Variance Gamma call against the length of the last step: Vibrato fails for short steps, Vibrato Saltando does not](assets/figures/variance_gamma-light.svg)![Error of the gamma of a Variance Gamma call against the length of the last step: Vibrato fails for short steps, Vibrato Saltando does not](assets/figures/variance_gamma-dark.svg)

## What each method cannot do

**Kou and Merton with `VibratoSaltando`**: the derivatives in the intensity ``λ`` and in the maturity are wrong, because the last jump moves with them. A warning appears. Use a Fourier method of FinancialFFT.jl for these two.

**Heston with `Vibrato`**: the paths have the error of their time steps, and so have the derivatives. Compare a European option with a Fourier method, and add steps.

**Variance Gamma, when ``T / κ`` is small**: the derivatives of high order in the spot do not exist at one strike, ``K = S_0 e^{(r - d - ψ) T}``, and close to it they are noisy. The derivative of order ``n`` of a call exists for ``T / κ > (n - 1) / 2``, and its simulation has a finite variance for ``T / κ > n - 1``. So a gamma needs a maturity longer than ``κ``. This is a property of the price, not of the method.

**Variance Gamma and Normal Inverse Gaussian, in ``κ``**: these derivatives are right, and the noisiest. With 500,000 paths the one of Variance Gamma has an error of about 3%.

**American options**: in Black–Scholes everything works, and the gamma needs more paths when there are more exercise dates. In the other models [the gamma is too low](usage.md#American-options).

## Two methods for tests

[`VibratoMonteCarlo.Conditional`](@ref) and [`VibratoMonteCarlo.ConditionalSaltando`](@ref) compute the last integral with a formula in the place of a rule. They take the same paths as `Vibrato` and `VibratoSaltando`, and price only European and binary options. They are useful to check the other two.
