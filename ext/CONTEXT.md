# Extensions

One extension per AD number type, plus the rules of Mooncake and Enzyme (Zygote: `src/03_inner_integration/chain_rules.jl`).

## Inputs

| Load | Why |
|:--|:--|
| `VibratoMonteCarloDualNumbersExt.jl`, `VibratoMonteCarloHyperDualNumbersExt.jl`, `VibratoMonteCarloForwardDiffExt.jl` | `v_mod` and `derivative_order` for each number type (`innermost_value` comes from `FinancialToolbox.PrimalValues`, with its methods and rules) |
| `VibratoMonteCarloMooncakeExt.jl` | `differentiates_floats` true, zero derivatives in a loop over the constants, `init_lrm_vec` by hand |
| `VibratoMonteCarloEnzymeCoreExt.jl` | the same for Enzyme: `differentiates_floats` is `within_autodiff()`, the constants inactive in a loop |
| `src/constants.jl` | `CONSTANTS`, the list of the functions without a derivative for every back-end, and what each one leaves out (#128) |
| `references/autodiff.md` | how to add a number type, the back-ends that differentiate floats, their gaps |

## Process

An extension only adds methods to `v_mod` and `derivative_order` (or rules); types and functions live in `src/`. Register a
new one in `[weakdeps]`, `[extensions]`, `[compat]` and `test/Project.toml`. A zero derivative is a name in `src/constants.jl`, not a
rule here.

## Outputs

Checked by `test/constants.jl` (the list, the marks and the rules), `test/backends.jl` (every backend, nested ForwardDiff), `test/taylor.jl`, `test/mooncake.jl`,
`test/enzyme.jl`, `test/zygote.jl`, `test/hessians.jl`.
