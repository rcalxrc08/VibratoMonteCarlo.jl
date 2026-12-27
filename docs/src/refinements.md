```@raw html
<div class="fc-page-head">
<p class="fc-kicker"><span>Theory</span> Variance and accuracy</p>
```

# Numerical refinements

The estimators of [Conditioning: Vibrato and Vibrato Saltando](@ref) are exact in theory; the following refinements make the inner expectation accurate in practice.
In all of them the inner law is Gaussian, ``X_T | X_{\tau} \sim \mathcal{N}(\mu, s^2)``, and the inner expectation is computed on the standardized variable ``Z = (X_T - \mu)/s``.

```@raw html
</div>
```

## Payoff Centering
The weights of the likelihood ratio method have zero mean, so a constant can be taken off the payoff for free.

!!! theorem "Centering"
    For ``n \ge 1`` and any ``c`` that does not depend on ``\theta``,

    ```math
    \partial^{n}_{\theta} V_0 = \mathbb{E}\left((\Phi(X_T) - c)\, B_n(\{\partial^{i}_{\theta} \log{f(X_T,\theta)}\}_{i = 1 : n})\right) .
    ```

    If ``\Phi`` is Lipschitz with constant ``\ell`` and ``X_T = \mu + s Z``, then with ``c = \Phi(\mu)`` the estimator of the first derivative in ``\mu`` has second moment at most ``3\, \ell^2``, for every ``s``, instead of about ``\Phi(\mu)^2 / s^2``.

!!! details "Proof"
    The density integrates to one for every ``\theta``, so all the derivatives of ``\int_{\mathbb{R}} f(x,\theta)\, dx`` are zero. They are the expectations of the weights, by the likelihood ratio formula with the payoff 1. This gives the first statement.

    The weight of the first derivative in ``\mu`` is ``Z / s``. Since ``|\Phi(\mu + s Z) - \Phi(\mu)| \le \ell\, s\, |Z|``, the centred estimator is at most ``\ell Z^2`` in absolute value, and ``\mathbb{E}(Z^4) = 3``. Without centering the estimator is
    ``\Phi(\mu + s Z)\, Z / s``, which is ``\Phi(\mu) Z / s`` plus a term of the size above.

We take ``c = \Phi(\mu)``, the payoff at the centre of the inner density, and add it back to the price. In Vibrato ``s = \sigma \sqrt{T - \tau}`` is small, so this is what keeps the variance of the delta under control. (In the logarithm of the price a call is
Lipschitz only on bounded sets; ``\ell`` becomes ``e^{\mu + s|Z|}``, with the same conclusion.)

With antithetic pairs ``\pm Z``, the second order term becomes ``\frac{1}{2}(\Phi(\mu + s Z) + \Phi(\mu - s Z)) - \Phi(\mu) \approx \frac{1}{2}\Phi''(\mu) s^2 Z^2``, which compensates the ``s^{-2}`` of the gamma score.
In practice this reduces the noise of the gamma estimated with inner Monte Carlo by a factor 10 to 80.

## Independent Inner Samples
The inner expectation is estimated with ``M`` samples ``Z_1, \dots, Z_M`` for each of the ``N`` outer paths.
If the same samples were used for every outer path, the inner error would be the same for all paths and would not average out: the estimator would converge, as ``N \to \infty``, to a biased value with error of order ``M^{-1/2}`` (deltas 8-15% off with ``M = 200``).
Drawing new inner samples for every outer path makes the inner errors independent, and the total error decreases with both ``N`` and ``M``.
With quasi Monte Carlo inner samples, the same Sobol points are randomly shifted modulo 1 for every outer path (Cranley-Patterson rotation [cranley1976](@cite)), which keeps each inner estimate unbiased.

## Quadrature
Alternatively, the inner expectation can be computed as a deterministic integral on a uniform grid in ``Z``.
The grid must reach far enough in the tails: for a call the payoff grows exponentially in the upper tail, and truncating at ``\pm 5`` standard deviations loses enough of the second order score terms to bias the volga by 3% to 45% on Variance Gamma. The default grid spans ``\pm 7`` standard deviations.

## Payoff Moments
The log density of a Gaussian is a quadratic polynomial in ``Z``, so the weight that carries the derivatives of order up to ``n`` is a polynomial in ``Z`` of degree ``2n``, whose coefficients depend on ``\mu`` and ``s`` but not on the node.
With nodes ``z_i`` and weights ``w_i``, the inner expectation and all its derivatives up to order ``n`` come from ``2n + 1`` moments of the centred payoff:

```math
M_k = \sum_i w_i (\Phi(\mu + s z_i) - \Phi(\mu)) z_i^k, \qquad k = 0, \dots, 2n
```

The moments are plain floating point sums, computed on many paths at once, and the derivatives of ``\mu`` and ``s`` enter only in the coefficients, once per path instead of once per node.
This is an identity, not an approximation: the numbers are those of the sum over the nodes, up to rounding.

For the Lévy processes integrated against the FFT density, the nodes lie at fixed distances from ``X_{\tau}``, so the density at the nodes is the same on every path and is computed once per price; each path adds only its payoff and the derivatives of ``X_{\tau}``.
