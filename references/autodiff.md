# Automatic differentiation: number types, extensions, Mooncake, Enzyme, Zygote

_Read before touching `innermost_value`, `v_mod`, an extension, or the element types of a simulation._ (Layer 3 reference: stable facts, loaded only when a stage CONTEXT.md lists it.)

## Extensions (`ext/`)

- Each AD backend is a Julia package extension (`VibratoMonteCarlo<Pkg>Ext`): DualNumbers, HyperDualNumbers,
  ForwardDiff, Mooncake, EnzymeCore (Enzyme). Zygote needs none: its rules are ChainRules rules in `src/`. The backends are declared under `[weakdeps]`/`[extensions]` in
  `Project.toml`, which requires Julia ≥ 1.9 (the package needs 1.11).
- To support a new number type:
  1. Add `ext/VibratoMonteCarlo<Pkg>Ext.jl` that does `import VibratoMonteCarlo: v_mod` and adds methods
     (`innermost_value` is `FinancialToolbox.PrimalValues.innermost_value`: a new number type gets its `primal_value` method in FinancialToolbox, `references/inner_integration.md`).
  2. When the type tells the order of its derivatives, add a method to `derivative_order(::Type)`: the Gaussian rules then
     integrate in blocks of paths, several times faster (`raise_order` adds to the order of the inner type, which may be
     unknown). A wrong order **drops derivatives without an error**: test the type against TaylorSeries, which never takes
     the blocks (`test/path_blocks.jl`). Without a method the type is integrated node by node, right and slower.
  3. Register the package in `[weakdeps]`, `[extensions]` and `[compat]`.
  4. Add it to `test/Project.toml`.
- `v_mod(x) = exp(x - innermost_value(x))` has a closed form where the type allows it, with the same bits as the `exp`: DualNumbers
  `dual(1, ε)`, hyper duals `Hyper(1, ε₁, ε₂, ε₁₂ + ε₁ε₂)`, ForwardDiff `Dual(1, partials)` and, nested, the inner closed
  form `w` with outer partials `w * partials` (ForwardDiff's own `exp` rule). Measured 2026-12-01: ForwardDiff gradients
  0.78-0.97 of the time. TaylorSeries keeps the generic `exp` (no closed form beyond its own recurrence).
- Extensions cannot define new types in the parent module, nor replace a method the parent already defines (so an
  optional dependency cannot swap in a better implementation when loaded).
- ForwardDiff is not a dependency (FinancialFFT 0.4 dropped DataInterpolations, which pulled it in): its extension is
  active only when the user loads it.

## The back-ends that differentiate floats: Mooncake, Enzyme, Zygote (#97)

They see `Float64` inputs, not a number type, so the constant `v_mod(::AbstractFloat) = 1` would drop every score term
without an error (split Gauss-Legendre would still be exact through its moving cut, the other rules would lose the jump of
a binary), and `carries_derivatives(::AbstractFloat) = false` the weight of `κ` and `T` on the law of `G_T`.

- `differentiates_floats(nothing)` (`src/01_methods/utils.jl`) is `false`, and `true` only in the code that Enzyme
  (`EnzymeCore.within_autodiff`) or Mooncake (an overlay) compiles. `v_mod` and `carries_derivatives` of a float ask it:
  the `exp` form, and `true`. It folds to a constant, so a plain price pays nothing. `derivative_order` of a float asks it too:
  0 in a plain price, unknown in the code of Enzyme and Mooncake. For Zygote `derivative_order(x)` of a value has a rule, as
  `carries_derivatives`: in the code of `PureLRM` call it on a value, not on a type, which gives a zero delta without an error.
- **`innermost_value` of a float** is FinancialToolbox's: from 0.8.10, in the code that Enzyme or Mooncake compile, it is a
  call that is never inlined and is opaque to LLVM, with a zero-derivative rule in each of its extensions (its D-016,
  FinancialToolbox#120). A rule on the identity alone is lost once it is inlined, and the derivative goes through, **without an error**.
  Measured 2026-12-21: Enzyme on Julia 1.11 (not 1.13) gave the derivative 1 for `exp(x - innermost_value(x)) x` at 3,
  exact 4, and Mooncake a zero second derivative of `v_mod` on every Julia when its gradient is differentiated from outside
  (DifferentiationInterface, below), not in its own Hessians. A rule on a
  function that returns its argument is not safe. Not fixed for Enzyme inside a CUDA kernel (FinancialToolbox#121).
- **The inner integration is not differentiated node by node (#147, D-021).** `moment_table` and `bridge_table` are constants. They call their loops through
  `natively`, a dynamic dispatch, because Enzyme compiles an inactive function in its own pipeline, where the loops over the paths do not vectorize
  (74 ms for a gradient in place of 22). A new constant with a long loop needs the same.
- **The constants for differentiation are one list, `CONSTANTS` in `src/constants.jl` (#128, D-018).** The extensions of Enzyme and
  Mooncake define their rules in a loop over it; Zygote reads the `@non_differentiable` marks of
  `src/03_inner_integration/chain_rules.jl`. A new function without a derivative in any argument, for any number type (checks,
  sizes, nodes, draws, or arguments stripped with `innermost_value`), is a name in the list and a mark, or an entry of
  `NOT_CHAINRULES`, `NOT_ENZYME` or `NOT_MOONCAKE` with the reason; `test/constants.jl` compares them. Before adding one:
  - it must not reach `differentiates_floats` in a way that matters (`derivative_order`, `carries_derivatives`, `v_mod`): the body of a
    constant runs as a plain call, so the score terms would be dropped without an error;
  - Enzyme: a call at every node or path costs more than the derivative it saves, and an array stored next to active ones needs
    runtime activity (check without `set_runtime_activity`);
  - Mooncake: a function that writes in an argument, or returns one, needs a rule that keeps the tangent and restores the
    argument, not the one of the loop. `exercise_dates` draws in a copy of the buffers for this reason.

## Mooncake

- The weights of `VibratoMonteCarloAnalytic` broadcast its float range with the trapezoid `PatternVector`; Mooncake
  needs PatternVectors 0.1.12 for it (PatternVectors#27, the range collected inside PatternVectors' Mooncake extension).
- `sampling = SobolMC()` fails under Mooncake in FinancialMonteCarlo's paths (bitcast in `Sobol.next!`,
  FinancialMonteCarlo#97, open 2026-12-06).
- `exercise_regions` and `exercise_dates` are zero-derivative (the regressions end in a foreigncall) (`set_seed!` has its rule in FinancialMonteCarlo's own Mooncake
  extension, and one here for the second order). The rules for the FFT of the density come from FinancialFFT's Mooncake extension.
- Use `Mooncake.Config(enable_nfwd = false)` in forward mode: the default path pushes `NDual` numbers through the code
  and fails.
- Known gaps: forward mode on arrays of options, since removed, did not finish in 2 h (reverse worked), smiles were not
  measured, reverse and Hessians of `Vibrato` on American options on Lévy and Hessians of the FFT `Vibrato` failed on
  `copy(::TwicePrecision)` in Interpolations (forward worked), measured before the switch to FinancialFFT 0.4 and not
  measured again. The Hessian of the FFT `Vibrato` on Kou still throws (2026-12-22: no forward rule for the foreigncall
  `jl_gc_disable_finalizers_internal`).
- The first call compiles for 2-30 min on each case, so ForwardDiff stays the better choice for few parameters.

- **Hessians (#96): `Mooncake.prepare_hessian_cache` and `value_gradient_and_hessian!!`.** Exact against ForwardDiff (1e-15,
  Mooncake 0.5.78, 2026-12-22) on `PureLRM`, `Vibrato` on Black-Scholes (Gauss-Legendre and `Standard`), American options on
  Black-Scholes and `VibratoSaltando` on VG with `κ` and `T`; the three of `test/hessians.jl` on Julia 1.11 and 1.13.
- Not `DifferentiationInterface.hessian` with `SecondOrder(AutoMooncakeForward, AutoMooncake)`: DifferentiationInterface
  0.7.22 has the code that calls Mooncake's Hessians, commented out, and differentiates the gradient itself. By then the
  rules are inlined and may be lost: the paths fail with an error (`memmove`, in the pullback of `randn!`), and a rule on an inlined identity is lost **without an error**. FinancialToolbox 0.8.10 and the rules of
  `init_lrm_vec`, `draw_subordinator` and `set_seed!` make it exact on `PureLRM` and VG from Julia 1.11.

## Enzyme (#97)

- Through EnzymeCore (`VibratoMonteCarloEnzymeCoreExt`), forward and reverse, every method: checked against ForwardDiff to
  1e-13 on Black-Scholes, Heston, Kou, VG and NIG (with `κ` and `T`), the FFT density and American options on
  Black-Scholes, on Julia 1.13, and on a part of the cases on 1.11.
- `Enzyme.set_runtime_activity(mode)`: Julia 1.11 needs it on many cases, Julia 1.13 for Hessians and in some calls
  (non-constant globals captured by the function). Without it Enzyme throws, it does not return a wrong number.
- Not with rules of `v_mod` and `carries_derivatives`: on floats both are constants, folded before Enzyme looks for a rule.
- On Julia 1.11 only, after Enzyme has run, ordinary calls that it compiled first may see `within_autodiff()` true: the
  prices are right (the weight is `exp(0)`, last digits at most) and took 1-4% longer. 1.13 is not affected.
- Hessians forward over reverse work; forward over forward fails to compile on `VibratoSaltando` on VG.
- Known gaps: the *paths* of VG and NIG (American options, `Vibrato` through the FFT density) fail in the samplers of
  Distributions and Random. American options on Heston and Kou work in reverse mode since the exercise policy is a constant (#128).

## Zygote (#97)

- ChainRules rules in `src/03_inner_integration/chain_rules.jl` (ChainRulesCore is a dependency again; FinancialMonteCarlo
  and FinancialFFT load it anyway). `PureLRM` only: gradients on every inner rule, smiles and the FFT density, and
  `Zygote.hessian`.
- The methods that simulate paths mutate arrays, which Zygote does not support. They call `seed_paths!` instead of
  `set_seed!`, whose rule throws an `ArgumentError` that says so: a new method with paths does the same.

## Number types (#45)

- `init_lrm_vec(vb_mc, mcBaseData, paths)` builds the inner samples, nodes and grids in `rng_type(paths)`
  (FinancialMonteCarlo's `get_rng_type` of the element type: Float32 for Float32 paths, Float64 for AD numbers), as do
  `node_row` and the CURAND samples on the GPU, and the Gauss-Legendre bounds take the type of `sigma`; Float64 models
  draw exactly the same numbers as before.
- A Float32 model gives a Float32 price with every method (`test/quality.jl`): `VibratoSaltando` on VG/NIG draws `G_T`
  in the type of the law (#89), the American bridge bounds and nodes take the type of the paths (#67).
- Payoffs and smiles broadcast as scalars through FinancialMonteCarlo's `Base.broadcastable`: no `Ref(option)`.
- Simulators derive their element type from a zero built out of all the parameters (`references/simulation.md`).

## Known gaps of the number types

- The FFT density path (`Vibrato` and `PureLRM` on non-Ito processes, European and American) takes `TaylorN` and nested
  ForwardDiff duals (`ForwardDiff.hessian`) (`[compat]` requires FinancialFFT 0.6, whose `FFTDensityInverter` is
  generic in the number type since 0.4). Hessians match hyper duals to ≈ 1e-10 relative on VG, NIG, Kou and Merton.
- `Vibrato` through the FFT density (European and American) does not take derivatives over `κ` on VG and NIG, for any
  number type: the path simulation builds `Gamma` with AD parameters. `PureLRM` does, and so does `VibratoSaltando`.
- `VibratoSaltando` on Kou and Merton: derivatives over `λ` or `T` are unsupported (a warning).
- On the GPU only isbits numbers: `references/gpu.md`.
