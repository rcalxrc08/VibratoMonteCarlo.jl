# Stage 03: inner integration of the last step

The vibrato step: the payoff integrated against the density of the last step, derivatives only in the density weight.

## Inputs

| Load | Why |
|:--|:--|
| `lrm.jl` | `log_density`, `innermost_value`, `v_mod`, `eps_value`, `carries_derivatives`, `SmileStrike`/`map_strikes`, the integrand with its baseline, `lrm_interface_vec!` per config × inner integration (`inner_samples!`, `inner_mean` for `Standard`; `stratified_samples!` for `Stratified`, host only), `trapezoid_weights`, `singular_points`, `lrm_paths` and the device matrices |
| `path_blocks.jl` | the Gaussian rules on blocks of paths, host only: `derivative_order`, `score_coefficients`, the payoff moments (`BlockMoments`, `add_node!`), the nodes of each rule (`block_nodes!`), `moment_paths`, and `table_paths` for the floats of Mooncake and Enzyme |
| `lrm_aug.jl` | the FFT density of the last step: `FFTStepLaw`, `fft_step_law`, `value_law`, the density at the nodes tabulated once per price (`DensityNodes`, `density_integral`, host), `aug_paths`/`aug_point` (blocks of `AUG_BLOCK_NODES` on the device), `floor_density` |
| `chain_rules.jl` | the ChainRules rules for Zygote: `v_mod`, `carries_derivatives`, `derivative_order`, the marks of the constants (their list: `src/constants.jl`), the error of the methods with paths |
| `references/inner_integration.md` | the core idea, the rules, smiles, inference |
| `references/autodiff.md` | `innermost_value` must strip every level; Mooncake, Enzyme and Zygote differentiate floats |
| `references/gpu.md` | the paths × nodes matrices |
| `references/method_limits.md` | bounds and node counts known to fail |

## Process

- Sample points from values only (`innermost_value(mu) + innermost_value(sigma) * z`); every derivative flows through `v_mod`.
- Keep the baseline: the value is unchanged, the derivative noise is cut 10-80×.
- What depends only on the path (`log(sigma)`, the baseline) is computed once per path in `IntegrandArguments`, never per
  node (D-008, #78).
- `LRMInterfaceArguments`/`IntegrandArguments` keep `@.` broadcasting over the paths only.
- The host loop and the device matrix of a rule must agree (tested to ≤ 4e-11): change both together.
- Two host codes per Gaussian rule, tested against each other (`test/path_blocks.jl`), D-016: the moments of the payoff when
  `derivative_order` knows the order of the number type (`moment_paths`) and for the floats of Mooncake and Enzyme (`table_paths`, where the
  moments are a constant, D-021), `lrm_interface_vec!` node by node for the others (TaylorSeries, ReverseDiff) and for `PureLRM`. A new rule implements both, or stays out of `BlockRule`.
- A loop of `path_blocks.jl` stays vectorized: no branch, `BranchFreeMath.exp` called directly (a wrapper is not inlined),
  floats only; the derivatives enter in `score_coefficients`, once per path. `@simd ivdep` only on a loop whose types are all
  inferred: a payoff of the user may not be (`inferred_payoff`, #136, D-019).
- On shared nodes the strike-independent terms of the integrand (prices, density weights `v_mod`) are computed once
  per path for a smile, then each strike adds its payoff (`smile_node_terms`/`smile_node_sums`, `device_node_terms`/
  `device_smile_sums`, #87): change them with the single-option integrand, term by term.
- A smile is integrated strike by strike (`map_strikes`, a `SmileStrike` per strike, no vector of options): on shared
  nodes (fixed-node rules), on the samples drawn once per path (`Standard`), on the tabulated density (FFT), one
  column per strike on the device. No array of the integrand per path on the host (#74).
- Uniform grids integrate with `trapezoid_weights` (PatternVectors), never with reductions over the nodes (#69).

## Outputs

`lrm_paths(mu, sigma, args, mcBaseData, vb_mc)` and `aug_paths(law, option, vb_mc, S_end, mcBaseData)`: one undiscounted
value per path (a matrix for a smile). Checked by `test/path_blocks.jl`, `test/gauss_legendre.jl`, `test/stratified.jl`, `test/taylor.jl`, `test/regressions.jl`,
`test/quality.jl` (inference), `test/cuda/runtests.jl`.

## Verify (Kaimon)

Run in a session of this project after a change here (`ex(q = false, ...)`; setup: `using VibratoMonteCarlo, FinancialMonteCarlo, FinancialToolbox, Test`; `bs, und = BlackScholesProcess(0.2), Underlying(100.0, 0.01)`, `m = Vibrato(MonteCarloConfiguration(10_000, 30), VibratoMonteCarloAnalytic(20, -5.0, 5.0))`). Observed 2026-11-21, Julia 1.13.4, FinancialMonteCarlo 0.9.0, FinancialFFT 0.6.3. The AD number types are test dependencies, not loadable from the project environment: derivatives are checked by `run_tests()`.

| Check | Expect |
|:--|:--|
| `@inferred pricer(bs, und, ZeroRate(0.01), m, BinaryEuropeanOption(1.0, 80.0))` | `Float64`, 0.8333 against `blsbin` 0.8367 (Monte Carlo error at 10 000 paths) |
| `run_tests()` (gauss_legendre, taylor, regressions, quality) | pass |
