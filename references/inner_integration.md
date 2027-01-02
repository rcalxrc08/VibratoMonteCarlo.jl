# The vibrato step and the inner integrations

_Stage 01 and 03 reference: the core idea, `innermost_value`/`v_mod`, the rules of the inner integration._ (Layer 3 reference: stable facts, loaded only when a stage CONTEXT.md lists it.)

## Core idea

1. Simulate the path with ordinary Monte Carlo up to `T - dt` (or up to the last jump time).
2. Price the last step by integrating the payoff against the known transition density, using the **likelihood ratio
   method (LRM)**. Sample points are built from `innermost_value(mu) + innermost_value(sigma) * z`, so the payoff argument carries no
   derivative. All parameter dependence flows through the density weight.
3. The density weight is `v_mod(log_density)`, where `v_mod(x) = exp(x - innermost_value(x))`. It has value 1, and its
   derivatives are the score terms at every order (an automatic Faà di Bruno).
4. The integrand is `(payoff - baseline) * v_mod(log_density) + baseline`, with `baseline` the payoff at the centre of
   the density (no derivative). The value is unchanged; the score terms have zero mean, so the derivatives lose the
   baseline times their integration error. This is the vibrato control variate: it cuts the MC-inner gamma noise 10-80×.

All of this sits in `src/03_inner_integration/lrm.jl`:

- **`innermost_value(x)`** strips the derivative part off an AD number. Each AD backend extension **must** implement it,
  recursively (`innermost_value(value(x))`), so that nested numbers (`ForwardDiff.hessian`) lose every level: stripping only the
  outer one leaks the inner derivatives into the payoff argument and gives wrong second derivatives. The base cases are
  `AbstractFloat` and `Integer` (an `EuropeanOption(1, 100)` keeps an `Int` maturity).
- **`v_mod(x)`** has a generic `exp`-based fallback. Backends may specialize it for speed or exactness (Dual, Hyper, only
  over `AbstractFloat` values; nested numbers use the fallback).
- **`lrm_interface_vec!(mu, sigma, args, mcBaseData, vb_mc)`** does the inner integration. It dispatches on the **MC
  config type × integration method** (below).
- `eps_value(x)`, not `eps(typeof(x))`: TaylorSeries does not define `eps`. `carries_derivatives(x)` is false on floats
  and integers.

## Blocks of paths and payoff moments (`src/03_inner_integration/path_blocks.jl`, D-016)

On the host the Gaussian rules do not evaluate the integrand node by node when the number type tells the order `N` of its
derivatives (`derivative_order`: 0 for floats, 1 for duals, 2 for hyper duals, the sum of the levels for nested numbers).

- At the node `z` the weight is `exp(α + β z + γ z²)`, where `α`, `β`, `γ` have value zero and carry the derivatives of `mu`
  and `sigma`: `δ = (v(μ) - μ) / σ`, `ρ = v(σ) / σ`, `α` the derivative part of `-log σ - δ² / 2`, `β = -δ ρ`, `γ` the
  derivative part of `-ρ² / 2`. Its series in `z` has the coefficients `c_0 = v_mod(-log σ - δ² / 2)`,
  `k c_k = β c_{k-1} + 2γ c_{k-2}`, zero above `k = 2N`: exact, not a truncation.
- So a path is `b Σ w_i + Σ_k c_k M_k`, `M_k = Σ_i w_i (p_i - b) z_i^k`, `b` the baseline: `2N + 1` sums of floats, and `2N + 1`
  products of AD numbers per path instead of a weight per node. A price without derivatives needs `Σ w_i p_i` only. A smile
  shares the prices at the nodes and the coefficients, one set of moments per strike; the result is a matrix of paths × strikes,
  as on the device.
- The loops run over the paths of a block (`PATH_BLOCK = 512`) at a fixed node, so they vectorize, with `BranchFreeMath.exp`
  of FinancialToolbox: Base's `exp` has branches and kept them scalar, which is why Float32 took the time of Float64 (#77).
  Along the nodes of one path the loop is too short.
- The random rules draw their samples path by path as before (`draw_block`): the same random numbers. They store the samples of
  a block, written by path and read by node, so with many samples per path the block is shorter (`paths_per_block`: 256 kB of
  samples, at least the paths of a cache line). With 512 paths for every count, `Standard(20_000)` was 3 times slower than node by
  node (2026-12-23); with these the prices take 0.45-0.97 of the time from 2000 to 20 000 samples, options and
  smiles, every sampling.
- TaylorSeries (its order is in the value) and ReverseDiff have no known order and keep `lrm_interface_vec!`, as does `PureLRM`, which has
  one point and is all that Zygote differentiates.
- The floats that Mooncake and Enzyme differentiate (#147, D-021): `moment_table` computes the moments of the paths in the same blocks. It is a
  constant for differentiation, and the back-end differentiates `sum_table!`, one weight per path. The order is not in the type: the table has the
  moments of `FLOAT_ORDER = 3` derivatives, one order more than a Hessian. A fourth derivative with them would be wrong, without an error. The bridge of the American options does the same (`bridge_table`).

## Integration-method types (`src/01_methods/utils.jl`)

- `AbstractVibrato` is the supertype.
- Each type implements `init_lrm_vec(vb_mc, mcBaseData, paths)`, which returns the inner sample points or grid.
- `Base.broadcastable` returns `Ref`, so these types are never broadcast over.
- `LRMInterfaceArguments(Z, option)` (`src/04_european/vibrato.jl`) and `IntegrandArguments(mu, sigma, option)`
  (`lrm.jl`) bundle the vector and option arguments so that `@.` broadcasts only over `mu_jump`/`sigma_jump`. Keep this
  pattern when adding methods.

## The rules, config × inner integration

- `MonteCarloConfiguration` × `VibratoMonteCarloStandard`: plain MC average.
- `MonteCarloConfiguration{<:AntitheticMC}` × `Standard`: antithetic average.
- `SobolConfig` × `Standard`: `cld(Nsim_lrm, 2)` points of a 1-D Sobol sequence, randomly shifted modulo 1 per path
  (Cranley-Patterson), through FinancialMonteCarlo's `normal_quantiles!` (AS241, FinancialMonteCarlo#96), each paired with its reflection.
- With `VibratoMonteCarloStandard` the inner samples are drawn again for every outer path from
  `FinancialMonteCarlo.host_rng(mcBaseData)` (the `Z` from `init_lrm_vec` is only a buffer). Sharing them across paths
  turns their error into a bias that does not average out (deltas were 8-15% off).
- any config × `VibratoMonteCarloAnalytic`: the trapezoid rule on a uniform grid `[x_min, x_max]` of `Npoints` (default
  200 on ±7), always in standard deviations of the log increment around its mean, with the weights 1, 2, ..., 2, 1 of
  `trapezoid_weights` (a `PatternVector`) times `step / 2`, the step read from the range (it was the rectangle rule, with
  the step from two reductions, until #69). `init_lrm_vec` returns the nodes and these weights times the normal density,
  computed once per price: an `exp` per node and path made the rule twice as slow (#74; 16 ms for a binary on 10 000
  hyper-dual paths with 20 nodes). The FFT density path takes the range itself (`analytic_grid`). On Gaussian paths that is the standard normal variable. On
  the FFT density (`lrm_aug.jl`, non-Ito processes) the integral is the same trapezoid; the mean and std come from the density
  (`FFTStepLaw`, built by `fft_step_law`), see the section on the FFT density below.
- The nodes of the Analytic and Gauss-Hermite rules whose weight is below `floatmin` are dropped (`normal_weights`, #77): in
  Float32, 86 of the 200 weights of Gauss-Hermite, 76 of them zero and 10 subnormal, on which every operation is slow.
- `VibratoMonteCarloGaussLegendre` (exported, `Npoints = 32` per piece, 48 until 0.8.3, D-012): Gauss–Legendre on `[-8.5, 8.5 + σ]` standard
  deviations (`GAUSS_LEGENDRE_Z`; the `+ σ` covers the `e^{σz}` growth of a payoff linear in `S`), split at the payoff's
  singular points (`singular_points(option)`: `log K` for European, binary and American options, every strike for
  smiles, none for other payoffs). Each piece is smooth, so with 48 nodes it is exact to about 1e-14 (1e-10 for call volgas at `σ√τ` ≈
  0.45; the default: table below), where Gauss–Hermite converges slowly across the kink or jump at the strike (13% of a binary's value per path
  with 200 nodes). It covers every Gaussian law, not the FFT density path.
  Worst relative error against 128 nodes on the same paths, by order of the derivative (`benchmark/gauss_legendre_nodes.jl`,
  2026-12-22: six models, derivatives in `S0` or `σ`, call, binary and window, `T` 0.1-5, `σ` 0.1-0.5, 1284 cases; 12 left
  out, Heston calls at orders 2 and 3, whose derivatives do not settle with any count):

  | Order | 16 | 20 | 24 | 28 | 32 | 48 |
  |:--|--:|--:|--:|--:|--:|--:|
  | 0 | 8e-4 | 2e-5 | 3.5e-7 | 3e-9 | 2e-11 | 2e-14 |
  | 1 | 4e-2 | 2e-3 | 4e-5 | 5e-7 | 5e-9 | 3e-9 |
  | 2 | 2 | 4e-2 | 1.4e-3 | 2e-5 | 2e-7 | 9e-12 |
  | 3 | 50 | 2 | 2.5e-2 | 2e-4 | 5e-6 | 3e-12 |
- `VibratoMonteCarloGaussHermite`: Gauss–Hermite. It is not exported.
- any host config × `VibratoMonteCarloStratified` (#103, experimental, not exported, `Nsim_lrm = 32`, `alpha = 0.5`,
  `profile = (1, 1, 1, 1)`): `cld(Nsim_lrm, 2)` strata of `|Z|`, one new sample in each per path, paired with its
  reflection and weighted by the probability of the stratum: unbiased for any payoff. Details below.
- Both Gauss rules take their nodes from FastGaussQuadrature (`gausshermite`, `gausslegendre`), a regular dependency.

## The FFT density of the last step (`src/03_inner_integration/lrm_aug.jl`)

The nodes sit at fixed distances `y_i` from `log S_t`, so the density there is the same on every path: `DensityNodes` tabulates it
once per price (D-016). What a path adds is the payoff at its nodes, `S_t exp(y_i)`, and the derivatives of `log S_t`: with
`δ = log S_t - v(log S_t)` the density at a node is `f(y_i - δ)`, FinancialFFT's interpolant is a cubic on each cell of its
grid, and `f(y_i - δ) = Σ_{k ≤ 3} f_k(y_i) δ^k` exactly, at every order. The weight of a node, `v(f) v_mod(log f)`, is `f` itself,
so no logarithm or exponential is left per node. The table keeps `min(N, 3) + 1` powers when `derivative_order` knows the
order `N` of `S_t`, all four when it does not; it serves every back-end, `PureLRM` included. Outside the Chernoff range, and
where the interpolant is below `eps`, the density is the constant `eps`. The device keeps `density_values` on the paths × nodes
matrix and `floor_density`.

## Score-adapted strata (`src/01_methods/stratification.jl`, #103)

- The bounds `b_j` cut the half line in pieces of equal mass under `q(t) = 2φ(t) ((1 - α) + α g(t) / E[g(|Z|)])`, with
  `g(t) = Σ_k λ_k |He_k(t)| / √(k!)`. `q` places the bounds only: the samples follow the normal law given their stratum,
  so a bound off by rounding moves the variance, never the expectation. No derivative, payoff or AD backend enters.
- `∫_t^∞ φ |He_k|` is in closed form between the roots of `He_k` (`d(φ He_{k-1})/dt = -φ He_k`), summed from the tail
  (5e-16 relative against quadrature up to `k = 6`); the bounds are roots of the tail of `q`, by a bracketed Newton.
- The design is a field of the method, `survival`: `P(|Z| > b_j)` in Float64, computed once in the constructor (20 µs
  at 32 evaluations, 0.4 ms at 512), so there is no global cache; `init_lrm_vec` converts it to `rng_type(paths)`.
- A sample is uniform on the image of its stratum in the lower tail `Φ(-|z|)`, where floats are dense, then
  `normal_quantiles!`. The uniform is `1 - rand`, in `(0, 1]`, so the last stratum never gives an infinite normal.
- The rule takes the same uniforms with every sampling of the configuration (always in pairs). `CudaMode` is refused in the
  constructor of the method (`check_inner`). Under Mooncake `strata_survival` has a zero derivative.

Time of another rule over the time of the strata (`α = 0.5`) at relative RMSE 1e-3, each rule at its best inner count
(`benchmark/stratified.jl`, 2026-12-22, Julia 1.13; Black-Scholes, Heston, Merton, Kou, VG, NIG × derivatives in `S0` or `σ`,
hyper duals): median [worst, best] over the 12 cases, above 1 the strata win. "Random" is `Standard` with the best of
plain, antithetic and Sobol; "any" adds the quadratures.

| Payoff | Order | against random | against any |
|:--|:--|:--|:--|
| call | 0 / 1 / 2 | 1.13 [0.81, 2.7] / 1.48 [1.08, 3.2] / 3.61 [1.06, 20.8] | 1.01 [0.31, 1.2] / 1.05 [0.36, 1.6] / 0.36 [0.03, 1.1] |
| binary | 0 / 1 / 2 | 1.10 [0.73, 1.7] / 1.69 [1.10, 2.2] / 1.82 [1.29, 4.6] | 1.03 [0.69, 1.2] / 1.10 [0.77, 1.8] / 0.72 [0.24, 1.4] |
| window, known jumps | 0 / 1 / 2 | 1.24 [1.03, 1.8] / 1.32 [0.99, 2.9] / 2.35 [1.21, 12.1] | 0.74 [0.28, 1.3] / 1.09 [0.32, 1.6] / 0.97 [0.09, 1.7] |
| window, unknown jumps | 0 / 1 / 2 | 1.18 [0.82, 1.4] / 1.20 [0.83, 2.9] / 2.35 [1.11, 11.7] | the same: no quadrature reaches the target |

- Worth it for second derivatives of payoffs whose jumps the package does not know. With known jumps a quadrature wins at
  second order, above all on VG and NIG.
- The best inner count goes from 2 to 512 with the model and the order. At the default 32 the strata against the random
  rules *at their best count* are at 0.59-0.90 (order 0), 0.96-1.02 (order 1) and 1.27-1.62 (order 2, medians).
- The gain on plain `Standard` at second order was checked on independent replications of the whole pricer: within a factor
  of about 2 of the prediction on most cases. **Not on Heston**, whose second derivatives have heavy tails (paths with a
  variance near zero): its order 2 numbers are not reliable for any rule.
- On fixed counts Gauss-Legendre with 48 nodes, its default then, paid for an accuracy that Monte Carlo cannot use: it
  took a median 1.8-3.1 times the time of the strata at 32, on the same table.
- Smiles take one pass per strike over the pairs: 2000 paths, hyper duals, 2 / 5 / 20 / 100 strikes 2.4 / 3.7 / 10 / 51 ms,
  antithetic `Standard` 3.3 / 5.2 / 15 / 70 ms at the same 32 evaluations.

## Smiles and inference

A smile is integrated strike by strike on every path (`map_strikes`): each strike is a `SmileStrike{O}(K, isCall)`,
whose payoff is FinancialMonteCarlo's `payout_strike`, the formula a smile shares with its single options, so no vector
of options is built per path (`smile_to_options` is not used). What follows is the node by node code, which the number types
of unknown order still take; the others take the blocks above. Fixed-node rules (Gauss-Legendre, Analytic,
Gauss-Hermite) integrate each strike on the same nodes (`vibrato.jl`, #42: the integrand of the whole smile built its
options and two vectors at every node, 182 MB for 2000 paths); `VibratoMonteCarloStandard` draws its samples once per
path and integrates each strike on them (`inner_samples!`, `inner_mean`), the FFT density path sums every strike
on the same table of the density. The sums take the integrand at each node without an array of
its values. Allocations per path, 1000 paths, Float64 and hyper duals alike (#74): a single option 2 → 0, a smile of two
with `Standard` 227-447 → 4, with the fixed-node rules 6-10 → 4, on the FFT density (VG) 293 → 46; prices unchanged to
2e-15.

On shared nodes (Analytic, Gauss-Hermite, `Standard` with every sampling) only the payoff and the baseline of the
integrand depend on the strike (#87): the prices `exp(z_adj)` (values) and the density weights `v_mod(log_density)` (the
derivatives) are computed once per path for the whole smile (`smile_node_terms`, two vectors per path; on the device
two paths × nodes matrices, `device_node_terms`), then each strike adds its payoff and one multiply-add per node
(`smile_term`, `integrand_lrm_base` term by term). Gauss-Legendre splits at each strike, so its nodes differ: one
integration per strike. Black-Scholes, 2000 paths × 10 steps, smile of 21 strikes, gradient in (σ, S0) (2026-12-06,
i7-8550U, fresh processes, two rounds): price 90-103 → 14-17 ms, ForwardDiff 215-239 → 22-24 ms, DualNumbers
700-720 → 52-55 ms, Mooncake 1.3-2.1 → 0.45-0.52 s; antithetic `Standard` price 205 → 28 ms, ForwardDiff 403 → 147 ms,
Mooncake 2.9 → 1.4 s. Single options and Gauss-Legendre unchanged (ReverseDiff on single options within noise, seven
samples each). Smiles equal to their strikes priced one by one to 1e-14 (values) and 5e-14 (Jacobians). ReverseDiff on a
smile of 2000 paths records GBs of tape: measure it on fewer paths.

Gauss-Legendre sums its pieces with `map` over
`segment_starts`/`segment_ends` (a tuple for an option, a vector for a smile), not a filtered generator, which is not
inferred: zero-length pieces contribute zero. Every pricer is inferred (`test/quality.jl`, with Aqua).

## On the device

The metrics call `path_mean(lrm_paths(mu, sigma, args, mcBaseData, vb_mc))`. On the host `lrm_paths` takes blocks of paths or
`lrm_interface_vec!` per path (above); for a `CudaConfig` it evaluates the integrand on a matrix of paths × nodes in one
broadcast and reduces along the nodes (`device_samples`, `device_option_paths`). Details in `references/gpu.md`.
