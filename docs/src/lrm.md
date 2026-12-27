```@raw html
<div class="fc-page-head">
<p class="fc-kicker"><span>Theory</span> Two ways to differentiate an expectation</p>
```

# Pathwise and likelihood ratio methods

A sensitivity is the derivative of an expectation. The derivative can go on the payoff, along each path, or on the density of the final price. The first way has little noise and needs a smooth payoff, the second takes any payoff and any order, and
its noise grows. The other methods of the package combine the two.

```@raw html
</div>
```

## The basic settings

The underlying is a positive process ``S_t``, with ``X_t = \log S_t``. A European option of maturity ``T`` pays ``\phi(S_T)``, that is ``\Phi(X_T)`` with ``\Phi(x) = \phi(e^x)``. Its price, without the discount, is

```math
V_0 = \mathbb{E}(\Phi(X_T)) = \int_{\mathbb{R}} \Phi(x)\, f(x,\theta)\, dx ,
```

where ``f(\cdot,\theta)`` is the density of ``X_T`` and ``\theta`` any input of the price: the spot, the rate, a parameter of the model. We look for ``\partial^n_\theta V_0`` as an expectation, so that the simulation that gives the price gives the
sensitivity too.

## Pathwise Method

The pathwise method and the likelihood ratio method are the two classic direct estimators of sensitivities [broadie1996](@cite), [glasserman2004](@cite). The first one differentiates the payoff along each path. ``Y_t = \partial_\theta X_t`` is called
the tangent process.

!!! theorem "Pathwise estimator"
    Let ``X_T`` be differentiable in ``\theta`` on almost every path, and ``\Phi`` differentiable out of a set that ``X_T`` hits with probability zero. If there is a variable ``M`` with ``\mathbb{E}(M) < \infty`` and

    ```math
    |\Phi(X_T(\theta_1)) - \Phi(X_T(\theta_2))| \le M\, |\theta_1 - \theta_2|
    ```

    for all ``\theta_1``, ``\theta_2`` near ``\theta``, then

    ```math
    \partial_\theta V_0 = \mathbb{E}\left(\Phi'(X_T)\, \partial_\theta X_T\right) .
    ```

!!! details "Proof"
    Almost surely ``X_T(\theta)`` is a point where ``\Phi`` is differentiable, so the ratios ``(\Phi(X_T(\theta + h)) - \Phi(X_T(\theta))) / h`` converge to ``\Phi'(X_T)\, \partial_\theta X_T`` as ``h \to 0``, by the chain rule. They are bounded by ``M``,
    which is integrable: by dominated convergence the limit of their expectations is the expectation of the limit.

For a call, ``\Phi(x) = (e^x - K)^+`` and ``\Phi'(x) = e^x\, \mathbb{1}_{e^x > K}``. In the models of the package ``X_T`` is ``\log S_0`` plus a term that does not depend on the spot, so ``\partial_{S_0} X_T = 1 / S_0`` and

```math
\Delta = \mathbb{E}\left(\frac{S_T}{S_0}\, \mathbb{1}_{S_T > K}\right) .
```

The hypothesis on ``M`` is what a jump of the payoff breaks. For a binary call, ``\Phi(x) = \mathbb{1}_{e^x > K}``, the derivative ``\Phi'`` is zero wherever it exists, and the estimator is zero on every path, while the price does depend on ``\theta``:
all the sensitivity comes from the few paths that cross the strike when ``\theta`` moves. The second derivative of a call has the same problem, since its first derivative jumps at the strike.

## Likelihood Ratio Method

The second way leaves the payoff alone and differentiates the density.

!!! theorem "Likelihood ratio estimator of order n"
    Let the density ``f(x,\theta)`` of ``X_T`` be positive and ``n`` times differentiable in ``\theta``, and let ``|\Phi(x)\, \partial^k_\theta f(x,\theta)|``, for ``k \le n``, be bounded for all ``\theta`` in an interval by an integrable function of
    ``x``. Then, on that interval,

    ```math
    \partial^{n}_{\theta} V_0 = \mathbb{E}\left(\Phi(X_T)\; B_n(\{\partial^{i}_{\theta} \log{f(X_T,\theta)}\}_{i = 1 : n})\right) ,
    ```

    where ``B_n`` is the complete exponential [Bell polynomial](https://en.wikipedia.org/wiki/Bell_polynomials) of order ``n``.

!!! details "Proof"
    The bound allows to differentiate ``n`` times under the integral, by dominated convergence:

    ```math
    \partial^{n}_{\theta} V_0 = \int_{\mathbb{R}} \Phi(x)\, \partial^{n}_{\theta} f(x,\theta)\, dx .
    ```

    Write ``f = e^{g}`` with ``g = \log f``. [Faà di Bruno's formula](https://en.wikipedia.org/wiki/Fa%C3%A0_di_Bruno%27s_formula) for the exponential is

    ```math
    \partial^{n}_{\theta} e^{g} = e^{g}\, B_n(\{\partial^{i}_{\theta} g\}_{i = 1 : n}) ,
    ```

    so ``\partial^n_\theta f = f\, B_n(\{\partial^{i}_{\theta} \log f\}_{i = 1 : n})``, and the integral against ``f`` is an expectation.

The derivatives ``\partial^i_\theta \log f`` are the scores, and ``B_n`` of the scores is the weight. The first order is the classic formula ``\partial_\theta V_0 = \mathbb{E}(\Phi(X_T)\, \partial_\theta \log f(X_T,\theta))``. The weight does not depend on the
payoff: a binary option costs as much as a call, and one simulation serves them all.

### Bell polynomials up to order 6

``B_0 = 1`` and ``B_{n+1} = \sum_{k=0}^{n} \binom{n}{k}\, B_{n-k}\, x_{k+1}``, which gives

```@eval
Main.DocumentationFormulas.bell_polynomials()
```

### Likelihood Ratio Method for Black and Scholes
The density is known in closed form for the simplest models; for the others it is computed from the characteristic function. In the model of Black and Scholes [blackscholes1973](@cite):

```math
X_t=\log(S_0)+(r-d-\dfrac{\sigma^2}{2}) t + \sigma W_t
```

```math
\log(f(x,S_0,r,d,\sigma,T)) = -\dfrac{1}{2}((\dfrac{x-(\log(S_0)+(r-d-\dfrac{\sigma^2}{2}) T)}{\sigma \sqrt{T}})^2 + \log(2 \pi)) - \log(\sigma\sqrt{T})
```

The scores are its partial derivatives. With ``\delta = \sqrt{T}`` and

```math
Z = \frac{x - \log(S_0) - (r-d-\frac{\sigma^2}{2}) T}{\sigma \delta}
```

which is a standard normal when ``x = X_T``, [Symbolics.jl](https://github.com/JuliaSymbolics/Symbolics.jl) generates from the `log_density` of the package:
```@eval
Main.DocumentationFormulas.lrm_scores()
```

The delta of a European option is then the expectation

```@eval
Main.DocumentationFormulas.lrm_delta()
```

or, in terms of ``W_T``,

```@eval
Main.DocumentationFormulas.lrm_delta_wt()
```

A check: the forward pays ``\Phi(x) = e^x``, its price is ``S_0 e^{(r-d)T}`` and its delta ``e^{(r-d)T}``. The formula above gives the same delta if

```math
\mathbb{E}\left(e^{-\frac{\sigma^2}{2} T + \sigma W_T}\, W_T\right) = \sigma T ,
```

which holds, because the exponential is the density that gives ``W_T`` the mean ``\sigma T`` (Girsanov).

### The variance of the weights

The price of this generality is noise. In the mean ``\mu`` of a Gaussian density with standard deviation ``s``, the weight of order ``n`` is ``He_n(Z) / s^n``, with ``He_n`` the Hermite polynomial and ``Z`` a standard normal
([Hermite form](spectral.md#Hermite-form-and-integration-by-parts)), and ``\mathbb{E}(He_n(Z)^2) = n!``. Its variance is

```math
\frac{n!}{s^{2n}} ,
```

which explodes when ``s = \sigma \sqrt T`` is small, and the faster the higher the order.

| | Pathwise | Likelihood ratio |
|:--|:--|:--|
| Differentiates | the payoff, along the path | the density |
| Payoff | continuous | any |
| Needs | the derivative of the path | the density |
| Orders | the first one, for a call | all |
| When ``s \to 0`` | the variance stays bounded | the variance of the weight grows like ``s^{-2n}`` |

[Conditioning: Vibrato and Vibrato Saltando](@ref) takes the first column for the path up to the last step, and the second one for what is left.

### Spectral Theorem for Black and Scholes
The scores above are polynomials of degree at most 2 in ``x``, so the weight of order ``n`` is a polynomial of degree
``2n`` in ``X_T``, and every sensitivity of order ``n`` is a combination, with coefficients that do not depend on the
payoff, of the prices of at most ``2n + 1`` contracts ``\mathbb{E}(\Phi(X_T) X_T^i)``. This is the Spectral Theorem; its
statement, its proof, its dual version in frequency space and the link with FinancialFFT.jl
([The Dual Spectral Theorem](https://rcalxrc08.github.io/FinancialFFT.jl/spectral/) in its documentation) are in
[The Spectral Theorem](spectral.md).
