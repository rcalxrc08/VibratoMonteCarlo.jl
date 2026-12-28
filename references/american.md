# American options

_Stage 05 reference._ (Layer 3 reference: stable facts, loaded only when a stage CONTEXT.md lists it.)

`src/05_american/vibrato_am.jl`, `pricer(process, rfCurve, Vibrato(mc, vb_mc), am_opt::AmericanPayoff)`: exercise at the
`Nstep` grid dates, policy from Longstaff–Schwartz (regression on `1, S, S²` of the in-the-money paths, `S` scaled by
`S0`, `innermost_value`s only). Two methods.

## Black–Scholes: vibrato over every exercise date

- Pass 1 (independent paths, values only, `exercise_regions`, a constant for differentiation with its simulation, #128) turns the regressions into exercise regions in log price
  (`positive_intervals`), fixed in price space.
- Pass 2 simulates `2 Nstep` half steps (same MC configuration, shared rng) so that every exercise date `t_k` is the
  midpoint of `[s_k, s_{k+1}]`, `s_k = (k - 1/2) dt`, where `log S_{t_k}` is a Brownian bridge (mean of the ends, std
  `σ √dt / 2`). The configuration is rebuilt with the field constructor
  `MonteCarloConfiguration(Nsim, 2Nstep, sampling, mode, rng, reseed)`, which keeps the random state; if
  FinancialMonteCarlo ever hides it, use `Accessors.@set`.
- Backwards over the dates for all the paths at once (`bridge_step`): a broadcast per piece on the device; on the host
  `host_bridge`, in blocks of paths with the moments of `references/inner_integration.md`, or `bridge_vibrato` path by path
  when the number type does not tell its order (D-016). With `P_k` and `E_k` the moments of the payoff and of 1 over the
  exercise region, a path becomes `discount Σ c_k P_k + W (1 - Σ c_k E_k)`: the density integrates to one, so the
  continuation region has no nodes, and a path that cannot reach the exercise region keeps `W`. `bridge_vibrato` integrates "exercise if in the region, else continue with the path
  value" against the bridge density (`lrm_segment`: Gauss–Legendre on each region piece, points from values,
  derivatives in `v_mod`); the payoff at `T` gets the usual vibrato over the last half step.
- Since the optimal boundary does not depend on `S0`, a policy fixed in price space gives the `S0` derivatives of every
  order (the regression error enters them only at second order).
- On Julia 1.10 a generator whose elements build a closure is not inferred, so the bridge sums its segments with
  `sum(f, segments)` over callable structs (`PayoffAt`, `UnitPayoff`), not
  `sum(lrm_segment(…, x -> payout_f(x, am_opt)) for …)`.

## Lévy and Heston: frozen decisions

The decision to exercise at `t_k` is taken at `t_{k-1}` and the cash flow is the vibrato expectation
`E[payoff(S_{t_k}) | S_{t_{k-1}}]` over one step (`frozen_laws` returns the paths and the laws of one step: `FrozenFFT`,
the FFT `FFTStepLaw` and its `value_law` for the values only regressions, which needs `VibratoMonteCarloAnalytic`, for
Lévy; `FrozenHeston`, Gaussian with the variance of the path from `simulate_with_vol`, for Heston; `step_payoffs`
smooths a set of paths at once). `exercise_dates` runs the regressions, values only and a constant for differentiation (#128), and
returns the date of each path. One AD cash flow per path at its exercise date. Any other model throws.

## Limits

The gamma of the frozen method misses the exercise boundary term; the BS bridge gamma is unbiased but its variance grows
with `Nstep`: numbers in `references/method_limits.md`. Never add a smoothing of the decisions to fix it. American
pricers return Float32 for Float32 models (#67, `test/quality.jl`). GPU split (regressions on the host, the rest on the
device): `references/gpu.md`.
