# Decisions

_Architecture decisions, oldest first. Append; a reversed decision gets a new entry that says "supersedes D-NNN"._
(Layer 3 reference.) Read before a refactor: a structure that looks accidental may be an entry here. Details stay in
the reference each entry points to.

## D-001 (by 2026-10-28, 86b4fc6) Sample from values, differentiate through the density weight

- **Decision:** sample points and payoffs see only `innermost_value` (every derivative level stripped); every derivative flows
  through the density weight `v_mod`.
- **Why:** the estimator must stay smooth in the inputs: derivatives of the sampled points would bring back the
  discontinuities of the payoff.
- **Consequences:** a new AD backend is an extension adding `innermost_value`/`v_mod` methods (`autodiff.md`); rule in
  `CLAUDE.md`.
- **Status:** active

## D-002 (2026-11-01, f53f13b; 2026-11-21, 4b8d89f) Smiles are priced strike by strike, no arrays of options

- **Decision:** pricers dispatch on smiles directly (`SmileStrike{O}(K, isCall)`, `map_strikes`), with no intermediate
  vector of option objects.
- **Why:** smiles 200 times lighter (#42 port), and the inner integration shares the draws of a path across strikes.
- **Consequences:** `european.md`, `public_api.md`.
- **Status:** active

## D-003 (2026-11-19, a25cdcc; #58, 0.6.0) Explicit exceptions, never `@assert`

- **Decision:** `check_argument` (`ArgumentError`) in method constructors, `check_domain` (`DomainError`) for values out
  of their domain.
- **Why:** `@assert` throws a generic error and may be disabled; FinancialCalibrator turns every `DomainError` of the
  loss into `Inf`, so a misconfigured method must fail before any pricing.
- **Consequences:** `conventions.md`.
- **Status:** active

## D-004 Every pricer reseeds first and stays inferred

- **Decision:** each public pricer calls `FinancialMonteCarlo.set_seed!(mcBaseData)` before drawing; pricers are
  `@inferred` in the tests.
- **Why:** reproducible prices, and derivatives computed by different AD passes on the same paths.
- **Consequences:** `conventions.md`, `testing.md`.
- **Status:** active

## D-005 (2026-11-20, 9d24eac; merged in PR #73 on 2026-11-21) Layered context (Interpretable Context Methodology)

- **Decision:** `CLAUDE.md` (L0), `CONTEXT.md` routing (L1), stage contracts (L2), `references/` (L3), `state/` (L4,
  added 2026-11-21); `test/context.jl` checks the module's include list against the contracts.
- **Why:** same layout as FinancialCalibrator; one contract per stage loads only what a task needs.
- **Consequences:** a change updates the contracts, references and `state/STATUS.md` it touches in the same commit.
- **Status:** active

## D-006 (2026-11-21, 698ddbd; #74) Weights that do not depend on the path are computed once per price

- **Decision:** the Analytic rule precomputes nodes and `trapezoid weights × φ(z) × step/2` once per price.
- **Why:** 4b8d89f cut allocations 20000 → 24 but made the Analytic binary 2x slower (an `exp` per node and path);
  allocation counts are not a proxy for speed.
- **Consequences:** hot-loop changes are timed before and after in fresh processes (`benchmark/CONTEXT.md`).
- **Status:** active

## D-007 (2026-11-22, #68) Rates and dividends through their integrals

- **Decision:** every drift over an interval and every discount goes through `interval_integral`, `add_drift`,
  `discount_factor` and `mean_rate` (`src/01_methods/utils.jl`), exact for numbers and FinancialMonteCarlo curves; with
  numbers they are the constant-rate formulas (dispatch), so constant-rate prices do not change. Code that needs one
  rate for every step (Heston's Euler scheme, the frozen laws of American options) refuses curves with `constant_rate`.
- **Why:** FinancialMonteCarlo 0.9 rates and dividends can be curves; `r * T` and `exp(-r * T)` on a curve failed with a
  `MethodError` in every European method.
- **Consequences:** rule in `CLAUDE.md`; `references/conventions.md`; `test/rate_curves.jl`.
- **Status:** active

## D-008 (2026-12-01, #78, #79) Work that depends only on the path is done once per path, not per node

- **Decision:** `IntegrandArguments` carries `log(sigma)` and the baseline of its path; `log_density(x, mu, sigma,
  log_sigma)`; on the device one `IntegrandArguments` per path (`path_arguments`); the bridge takes `log(s)` once per
  segment. The FFT density of the last step is evaluated node by node (`AugNodes`, FinancialFFT's scalar `f(y)`) only
  when it or the path carries derivatives; with floats the vectorized `density_values` stays (it is faster there).
- **Why:** profiled 2026-12-01: per-node `log(sigma)` and baseline were about half of the inner integration; with AD
  numbers `density_values` builds about ten arrays per path. A/B (fresh processes, best of 5 × 3-4 rounds, 10000 × 10):
  Gaussian rules 0.35-0.90 of the time on every back-end (#78); FFT `Vibrato` ForwardDiff 0.51-0.73, hyper duals
  0.78-0.89 (#79); the per-node FFT path with floats was 1.15-1.30 slower and is not used for them.
- **Consequences:** prices bit-identical; a few AD derivatives move in the last ulp, because `muladd` may or may not fuse
  depending on the inlining context. Timings on this laptop scatter by up to ±30% between rounds: changes of a few percent
  (#77) cannot be measured here.
- **Status:** active; on the host the FFT density is no longer evaluated per path but tabulated once per price (D-016).

## Search visibility (2026-12-02)

The docs set `canonical` to https://rcalxrc08.github.io/VibratoMonteCarlo.jl/, so the versioned and unversioned copies of a page count as one for search
engines, and `CITATION.cff` gives GitHub and Zenodo the citation metadata; the GitHub description, homepage and topics
were set at the same time.

## D-009 (2026-12-10, #85) No `@inline` on the per-node integrand

- **Decision:** the per-node functions (`integrand_lrm_base`, `integrand_lrm_vec`, `integrand_lrm_vec_anti`,
  `bridge_integrand`, the closures of the node sums) are left to Julia's inliner, without `@inline`.
- **Why:** with AD numbers, and in a few `Float64` paths (Gauss-Legendre, antithetic Standard, FFT, the American
  bridge), one call per node is left (`code_typed`, Julia 1.13.5). `@inline` on all of them removes it: Analytic,
  Gauss-Hermite and Gauss-Legendre with AD numbers 0.75-0.94 of the time, the bridge 0.83-0.96. But plain Standard is
  slower (hyper duals 1.00-1.02, ForwardDiff hessian 1.02-1.08): its per-node call only moves into the `Base.Fix2` that
  `mean` calls, and drawing the samples dominates. The Analytic hessian moves by up to 6 ulp, and `@inline` on the FFT
  node closure is slower (1.04-1.13). The rule of #85 (faster in every case and bit-identical) is not met. A/B in fresh
  processes, best of 5 × 4 rounds, 10000 × 10; the tables are on the issue.
- **Consequences:** a new `@inline` on the pricing path needs the same A/B on every rule and number type.
- **Status:** active

## D-010 (2026-12-22, #103) Score-adapted strata: experimental, not exported, no default changed

- **Decision:** `VibratoMonteCarlo.VibratoMonteCarloStratified` stays unexported and opt-in, on the host only. `α = 0.5` and
  32 evaluations are its defaults; the strata come from closed forms and depend on nothing but the method.
- **Why:** at fixed global RMSE it beats the existing random rules by a median 1.8-3.6 times at second order, but only
  1.1-1.7 at orders 0 and 1, where it loses on some cases; the 2 times of #103 against the *best* rule is met only at second order on
  payoffs whose jumps the package does not know. With known jumps a quadrature is as good or better. `α = 0` (equal
  probabilities) loses a median 2 times at second order, `α = 1` up to 1.65 times on values.
- **Consequences:** `references/inner_integration.md` has the table, `benchmark/stratified.jl` reproduces it.
- **Status:** active

## D-011 (2026-12-22, #97, #96) The back-ends that differentiate floats stop at a function that is never inlined

- **Decision:** Enzyme and Mooncake share one hook, `differentiates_floats(nothing)`, true only in the code they compile:
  `v_mod` of a float takes its `exp` form and `carries_derivatives` is true. `innermost_value` of a float is then a call that
  is never inlined, opaque to the compiler, with a zero-derivative rule: here at first, in FinancialToolbox from 0.8.10
  (its D-016), which this package requires and whose function it imports. Zygote takes ChainRules rules,
  on `PureLRM` only; the methods with paths call `seed_paths!`, whose rule throws an `ArgumentError`.
- **Why:** Enzyme and Zygote dropped every score term without an error. Rules on `v_mod` and `carries_derivatives` do not
  reach Enzyme (constants, folded first), and a rule on an identity is lost once it is inlined: wrong gradients with Enzyme
  on Julia 1.10 and 1.11, wrong Hessians with Mooncake through DifferentiationInterface (VG, `κ` and `T`: off by 18% of the largest entry), both
  silent. Mooncake's own Hessians (`prepare_hessian_cache`) were right without it: first blamed on Mooncake, corrected
  2026-12-22 (#96).
- **Consequences:** `references/autodiff.md`; prices do not change; Julia 1.10 stays supported; a rule that must stop a
  derivative is tested at second order too (`test/hessians.jl`). `differentiates_floats` stays here: `v_mod` and
  `carries_derivatives` need it.
- **Status:** active

## D-012 (2026-12-22, #106) Gauss-Legendre: 32 nodes by default instead of 48

- **Decision:** `VibratoMonteCarloGaussLegendre()` has 32 nodes per piece. The bridge of the American options keeps 48.
- **Why:** 48 nodes reach rounding, which no Monte Carlo error needs, at about 1.5 times the cost. 24 nodes, the proposal of
  #106, were enough at a relative RMSE of 1e-3 up to second order, but not at 1e-4 (14 of 318 second derivatives above it) nor on
  third derivatives (20 of 318 above 1e-3). With 32 every case stays below 1e-5 up to third order.
- **Consequences:** prices and derivatives with the default move below 1e-5 (relative), hence a minor release; a test that
  compares down to rounding asks for 48 nodes. `references/inner_integration.md` has the table,
  `benchmark/gauss_legendre_nodes.jl` reproduces it.
- **Status:** active

## D-013 (2026-12-22, #76) Error estimates of the price only, on the values of the paths

- **Decision:** the methods that simulate paths define `reduce_paths(reduction, …)`; `pricer`, `variance` and `confinter` are reductions.
  `variance` and `confinter` throw an `ArgumentError` for `PureLRM`, American options and inputs with derivatives.
- **Why:** one simulation code for the price and its error. The number of a case without an estimate would look like one: `PureLRM`
  has no paths, and the derivative of a variance through the score weights is wrong. `SobolMC` returns a number, documented as
  no error estimate, because FinancialMonteCarlo's own functions do.
- **Consequences:** prices and derivatives are bit for bit the same (900 cases, 2026-12-22); the error of a Greek, from the
  partials of the same values, is not done.
- **Status:** active

## D-014 (2026-12-22, #99) Tests go through the public API

- **Decision:** a test calls exported or documented names. An internal is tested only for what no price can isolate, with the
  comment "Internals on purpose": the numerics of `log_gamma` and of the subordinator density, the Heston Sobol paths against
  FinancialMonteCarlo's, the weight `v_mod` under Enzyme and DifferentiationInterface.
- **Why:** an internal called by its test looks covered when nothing else calls it.
- **Consequences:** the bugs of the replaced tests were put back one by one, and the new tests fail on each (2026-12-22). To
  look for dead code, run the coverage through CoverageTools (`amend_coverage_from_src!`): the raw trace of Julia omits the
  functions that were never compiled, and showed 99.9% instead of 87%. The rest is `CudaMode` code, but for one-line methods folded
  at compile time and the `segment_*` methods of vectors, kept for a `singular_points` that returns one.
- **Status:** active

## D-015 (2026-12-22, rcalxrc08/FinancialMonteCarlo.jl#94) Pricing plans through the generic one, for now

- **Decision:** the methods have no `plan_structure` of their own: `solve(plan, payoff)` is `pricer`, and `test/plans.jl` checks
  the prices and the derivatives. No code here, the compat floor of FinancialMonteCarlo goes to 0.12.2.
- **Why:** the author's choice: one interface for every method now, the savings later. What could be kept (the normals of the
  outer paths, the paths of a fixed model, the density of the last step) differs per method and holds the memory of the paths.
- **Consequences:** a plan costs what `pricer` does. The specialised plans are #114.
- **Status:** active

## D-016 (2026-12-23, #77) On the host: blocks of paths with payoff moments, and the FFT density tabulated once per price

- **Decision:** when the number type tells the order of its derivatives (`derivative_order`: floats, DualNumbers,
  ForwardDiff, HyperDualNumbers), the Gaussian inner rules and the bridge of the American options sum moments of the payoff
  in plain floats over blocks of 512 paths (fewer when a random rule has many samples per path), and the AD numbers enter
  once per path, in the coefficients of the moments (`path_blocks.jl`, `host_bridge`). Every other number type keeps the
  node by node code. The FFT density at the nodes is tabulated once per price for every number type (`DensityNodes`).
- **Why:** a profile (2026-12-22) showed the time in one scalar `exp` per node and path, in the AD weight of each node, and
  in the interpolation of the same density on every path. Base's `exp` has branches, so the loops did not vectorize and
  Float32 took the time of Float64 (#77); FinancialToolbox's `BranchFreeMath.exp` over the paths of a block does. Both
  reformulations are exact: the series of the weight ends at the power `2N` for derivatives of order `N`, and the
  interpolant is a cubic on each cell.
- **Measured** (`bench/pricers.jl`, now the suite of `benchmark/benchmarks.jl`, 2026-12-23, Julia 1.13, 4 cores, fresh processes, best of 2 rounds, 20 000 paths × 10
  steps, American 5 000 × 20; new time over old, over the options and smiles of the group):

  | Methods | Float64 | Float32 | Gradient | Second derivative |
  |:--|:--|:--|:--|:--|
  | fixed nodes (Gauss-Legendre, Analytic, Gauss-Hermite) | 0.28-0.59 | 0.08-0.42 | 0.07-0.37 | 0.09-0.38 |
  | random nodes (Standard 20 and 2000, Stratified 32) | 0.33-0.91 | 0.24-0.82 | 0.23-0.62 | 0.16-0.61 |
  | FFT density (Kou, VG) | 0.12-0.16 | 0.10-0.14 | 0.10-0.12 | 0.09-0.13 |
  | American put | 0.09-0.37 | 0.06-0.22 | 0.08-0.41 | 0.08-0.37 |
  | closed forms, one broadcast for every option | 0.65-0.75 | 0.52-0.75 | 0.65-1.01 | 0.98-1.03 |

  Other sizes (2 to 20 000 samples or nodes, 100 strikes, 20 to 200 000 paths, 100 exercise dates) take 0.02-0.97 of the
  time. `PureLRM` and the gradients of Enzyme and Mooncake take the same time as before, within the noise. The simulation of
  the paths is now most of the time of the cheap cases; storing the whole matrix of paths is FinancialMonteCarlo#28, not
  touched here.
- **Consequences:** two host codes per Gaussian rule, compared in `test/path_blocks.jl`; a back-end that knows its order
  defines `derivative_order`, one that forgets is slower, not wrong; one that claims too low an order loses derivatives, so
  the test compares hyper duals and nested ForwardDiff with TaylorSeries, which takes the node by node code. Prices move by
  rounding (5e-14 relative at most). `lrm_paths` returns a matrix of paths × strikes for a smile on the host too. D-009
  stands: no `@inline` was added to the node by node code; the coefficients of a path are inlined (48 → 3 ns for a
  gradient). The first price of a session compiles for about 0.3 s longer (1.2 → 1.5 s).
  With `Float32` inputs that carry derivatives the price is `Float32` on the host (`Hyper{Float32}` in and out), where 0.10.0
  gave `Float64`, the type of the nodes of AD numbers (`rng_type`); the device keeps the node by node code and `Float64`.
- **Status:** active

## D-017 (2026-12-24) The benchmarks run with AirspeedVelocity.jl

- **Decision:** `benchmark/benchmarks.jl` defines `SUITE`, and AirspeedVelocity.jl's GitHub action compares it with the default branch on every
  pull request, in one comment. The same layout and the same workflow file in every package of the author. The scripts whose numbers are in the
  docs or in the references stay in `benchmark/`, run by hand.
- **Why:** the packages had five runners of their own, and this one had scripts run by hand and no comparison on a pull request. An established library replaces them (the author's choice, 2026-12-24).
- **Consequences:** the folder is `benchmark/`, as in the other packages; `bench.jl` (seven prices printed) is gone and `pricers.jl` became the suite; each version is measured once, in one process, on a shared runner, so a ratio beyond 20% is measured again in
  alternating processes before it is believed (rcalxrc08/FinancialFFT.jl#162). No timings on the pushes to the default branch.
- **Alternatives:** a package of the author with alternating processes (one more repository); identical scripts copied in every package.
- **Status:** active

## D-018 (2026-12-27, #128) One list of the constants for differentiation

- **Decision:** `CONSTANTS` in `src/constants.jl` (included last) names every function without a derivative in any argument. The extensions
  of Enzyme and Mooncake define their rules in a loop over it; `NOT_CHAINRULES`, `NOT_ENZYME` and `NOT_MOONCAKE` hold what a back-end
  leaves out, with the reason. The marks of ChainRules stay in `chain_rules.jl`. `test/constants.jl` compares the list, the marks and the
  rules. As in FinancialFFT (its D-027).
- **Why:** ChainRules, Enzyme and Mooncake do not read each other's marks: 11, 7 and 5 functions, by hand, and nothing said which
  differences were meant.
- **New constants, found by profiling:** the exercise policy of the frozen American options (`exercise_dates`), the simulation of the
  policy paths on Black-Scholes (in `exercise_regions`), the payoffs at values (`payout_s`, `payout_f`), the moments of the FFT density
  with the stripping of its values (`grid_moments`), the density on values (`value_law`), the checks of the constructors with their messages.
- **Measured** (Julia 1.13.4, Mooncake 0.5.81, Enzyme 0.13.235, 200 paths × 5 steps, fresh alternating processes, minimum of 3 rounds,
  new time over old): Mooncake 0.68-0.70 on the Gaussian gradients, 0.51 and 0.72 through the FFT density, 0.94, 0.23 and 0.34 on American options
  on Black-Scholes, Heston and Kou; Enzyme 0.74-0.77 forward on the last two, whose reverse mode failed and now works, 0.91-1.01 elsewhere;
  Zygote 0.91-1.00; prices and ForwardDiff unchanged (1.00-1.02).
- **Consequences:** a new constant is a name in the list and a mark, or an exception with its reason. `derivative_order`, `moment_count`,
  `carries_derivatives` and `v_mod` ask `differentiates_floats` and are never in it. `Vibrato` on American options on Kou takes
  derivatives over `T`, because the policy law no longer carries them.
- **Alternatives:** a Mooncake rule by hand for `stratified_samples!`, that restores its buffers: the loop rule gave the right gradients
  1.7 times faster there, but it breaks the contract of a rule that writes in an argument. Not taken, the rule is experimental.
  Payoffs inactive for Enzyme: 1.1-1.2 times slower.
- **Status:** active

## D-019 (2026-12-28, #136) `@simd ivdep` only over a payoff that is inferred

- **Decision:** `add_node!` has two loops: with `ivdep` when the compiler infers one concrete type for the payoff (`inferred_payoff`), with
  `@simd` alone when it does not. The frozen American options take their payoffs from the option on values (`value_option`), so that
  a dual maturity gets the fast loop too.
- **Why:** when only the maturity is a DualNumbers or HyperDualNumbers number, FinancialMonteCarlo's `vanilla_payout` returns a `Float64`
  or a dual. Julia keeps such a `Union` in one stack slot, the same at every iteration, and `ivdep` marks the accesses to this slot as
  independent too: with AVX-512 LLVM stores the payoff of the last path of a vector and reads it for all of them. Every price of an
  `AmericanOption` on Heston with such a maturity was wrong (240 of 240), and so was a European payoff of the user on `vanilla_payout`. Seen on Julia 1.12.4 and
  1.13.4 in a few lines without packages, not on 1.11.8 and not with `-C haswell`. The source has no dependency between iterations: a
  defect of the compiler, though Julia documents `ivdep` for non-generic code only. Reported: JuliaLang/julia#66221.
- **Measured** (Xeon with AVX-512, Julia 1.13.4): the other prices and derivatives are the same bit for bit (960 cases), no time went up.
- **Alternatives:** no `ivdep` at all: up to 1.9 times as long per node for a hessian on short blocks. The payoffs in a buffer first: 1.2-1.4
  times on blocks of 512 for a price. The option on values only: leaves the payoffs of the user wrong.
- **Status:** active

## D-020 (2027-01-02) The benchmark suite has a row for each path, not every number type on every case

- **Decision:** about 60 rows in place of 128. Every inner rule on Black–Scholes, every kind of last step on a smile, then the Greeks of a binary option, with each back-end that differentiates these methods.
- **Why:** in the comments of the past pull requests 102 of the 128 rows always moved together. No row had a binary option, which is what these methods are for, nor Mooncake, Zygote or Enzyme.
- **Consequences:** how a row is chosen is in `benchmark/CONTEXT.md`.
- **Status:** active

## D-021 (2027-01-02, #147) Mooncake and Enzyme differentiate one sum per path, not the nodes

- **Decision:** for the floats that these two differentiate, the moments of the payoff at the nodes are a constant (`moment_table`, `bridge_table`), computed in
  blocks of paths as for the other number types (D-016). They differentiate the last sum, where the weight of the density enters once per path.
- **Why:** a float does not tell the order of its derivatives, so they kept the code node by node: 15 to 28 prices for a gradient, where the simulation alone costs 2 to 4.
- **Measured** (i7-8550U, Julia 1.13.4, 20 000 paths, gradient in three inputs, ms): binary on Black–Scholes 271 to 27 with Mooncake and 290 to 22 with Enzyme, ForwardDiff 16. An American put on Black–Scholes (5000 paths, 20 steps) 1348 to 181 and 1849 to 196.
- **Consequences:** the order has a bound, `FLOAT_ORDER = 3`, since nothing tells it: gradients, Hessians and one order more are exact. The loops run through a dynamic
  dispatch (`natively`), because in Enzyme's pipeline they do not vectorize.
- **Alternatives:** a rule for each back-end with the closed-form partials of a path: three sets of rules, and a second derivative would need a rule of its own.
- **Status:** active
