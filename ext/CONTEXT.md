# Extensions

One extension per AD number type, plus the rules of Mooncake and Enzyme (Zygote: `src/03_inner_integration/chain_rules.jl`).

## Inputs

| Load | Why |
|:--|:--|
| `VibratoMonteCarloDualNumbersExt.jl`, `VibratoMonteCarloHyperDualNumbersExt.jl`, `VibratoMonteCarloForwardDiffExt.jl` | `v_mod` for each number type (`innermost_value` comes from `FinancialToolbox.PrimalValues`, with its methods and rules) |
| `VibratoMonteCarloMooncakeExt.jl` | `differentiates_floats` true, zero derivatives: `detached_value` (`innermost_value` of a float), `exercise_regions`, the seeding, the nodes and the draws |
| `VibratoMonteCarloEnzymeCoreExt.jl` | the same for Enzyme: `differentiates_floats` is `within_autodiff()`, the same functions inactive |
| `references/autodiff.md` | how to add a number type, the back-ends that differentiate floats, their gaps |

## Process

An extension only adds methods to `v_mod` (or rules); types and functions live in `src/`. Register a
new one in `[weakdeps]`, `[extensions]`, `[compat]` and `test/Project.toml`.

## Outputs

Checked by `test/backends.jl` (every backend, nested ForwardDiff), `test/taylor.jl`, `test/mooncake.jl`,
`test/enzyme.jl`, `test/zygote.jl`, `test/hessians.jl`.
