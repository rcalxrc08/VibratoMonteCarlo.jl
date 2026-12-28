# Tests

_What each test file covers, seeds and tolerances, durations._ (Layer 3 reference: stable facts, loaded only when a stage CONTEXT.md lists it.)

`test/runtests.jl` includes an **explicit list** of files, so new test files must be added there. Each file guards on
`TEST_UTILS_LOADED`, so you can also `include` it on its own. The suite takes about 12 min on Julia 1.11; the GPU tests
about 4 min on an MX150.

## Files

- `utils.jl`: loads every AD backend, defines model constructors (`kou`, `merton`, `heston`, `variance_gamma`) and
  `test_value_and_derivatives` (value, 1st and 2nd derivative vs a reference, for `Hyper` and `Taylor1`).
- `context.jl`: the context layers follow the code (every file a contract lists exists, every included source file and
  every reference is reached from a contract or CLAUDE.md, every contract is routed from the root CONTEXT.md). Seconds.
- `backends.jl`: all five AD extensions give the same BS price, delta and gamma, including nested ForwardDiff
  (`ForwardDiff.hessian`). No method ambiguities in `pricer` (`Test.detect_ambiguities`).
- `vibrato_models.jl`: Kou/BS/Heston/VG × {standard+analytic, standard+MC, antithetic+MC, Sobol+MC}. Compares against
  Lewis, `blsprice`, or the MC pricer (Heston). `PureLRM` on Heston through the FFT density against Lewis (calls at three
  strikes; the gradient in `S0` and the vol of vol on ±10 standard deviations, 1e-5).
- `forwarddiff.jl`: multi-partial ForwardDiff duals (Merton, BS).
- `taylor.jl`: `Taylor1` inputs with Gauss–Hermite integration, against references; on Heston and the FFT density
  against hyper duals on the same paths (1e-9; 2e-3 on the second derivatives of a Heston call or American put when paths
  reach the variance floor, `references/method_limits.md`, and 1e-9 on a model where none does); `TaylorN` on Heston against ForwardDiff; `TaylorN` and
  `ForwardDiff.hessian` through the FFT density (Kou) against hyper duals.
- `regressions.jl`: one case per fixed bug (Heston antithetic correlation sign, Sobol ignored on Heston and on `G_T`,
  antithetic ignored on `G_T` (#29), Sobol and antithetic ignored on the Kou and Merton jumps (#30), `PureLRM` default
  Analytic grid, Kou last-jump-time alignment, shared inner samples, ±5σ default Analytic bounds, ReverseDiff over `S0`, `σ`, `r`, `d` of
  `VibratoSaltando` and `ConditionalSaltando` on Kou and Merton against ForwardDiff (#80)). The antithetic Kou
  test (std of the delta, antithetic against plain) runs 256 seeds with a threshold of 1.2: the true ratio is about 1.45
  (1.51 on 384 seeds), ±0.13 on 128 seeds; on seeds 1:32 it went from 1.78 to 1.37 with FinancialMonteCarlo 0.9.
- `levy.jl`: VG and NIG value, delta and gamma against Lewis, for `VibratoSaltando` and the FFT `Vibrato`. Derivatives
  over `κ` and `T`: `log_gamma`, `subordinator_log_density` against `logpdf`, `ConditionalSaltando` against Lewis, all
  AD backends agree, a smile against its options alone, and no weight without derivatives.
- `american.jl`: `Vibrato` on American options. BS put value, delta and gamma against a Crank–Nicolson PDE of the
  Bermudan with the same dates (`bermudan_pde`, defined in the file); calls without dividends against the European price
  (BS and Kou with gamma, Heston value and delta against the MC pricer); all AD backends agree; Heston with a `Dual` or `Hyper`
  maturity, on the five Gaussian rules, against the plain price and ForwardDiff (#136). This one and the payoff of the user in `path_blocks.jl`
  can only fail on a processor with AVX-512 and without `--check-bounds=yes`, which `Pkg.test` sets: after a change to the loops of
  `path_blocks.jl`, run the two files with `julia --project=test`.
- `plans.jl`: `init`/`solve`/`with_model`/`with_market` of FinancialMonteCarlo with every method: the prices and the
  ForwardDiff derivatives of `pricer` bit for bit; the score terms of a binary under Mooncake and Enzyme.
- `conditional.jl`: `ConditionalSaltando` (Kou, Merton, VG, NIG; European and binary) against `VibratoSaltando` on the
  same paths, calls and puts (Gauss–Hermite within its quadrature error, Gauss–Legendre to 1e-12, on VG and NIG also over `κ` and `T`),
  `Conditional` against `Vibrato` on BS, and the warning when differentiating over `λ`.
- `gauss_legendre.jl`: `VibratoMonteCarloGaussLegendre(48)` (the default 32 nodes in a testset of their own, #106) through `PureLRM` on BS against `blsprice`/`blsbin` to 1e-9
  (calls, puts, binaries, short and long maturities, strikes outside the bounds), with ForwardDiff Hessians, ReverseDiff,
  DualNumbers, `Taylor1` and a smile.
- `path_blocks.jl` (D-016): the blocks of paths (hyper duals) against the node by node code (TaylorSeries) on the same paths,
  more than two blocks of them (and the shorter blocks of `Standard(1000)`): the five Gaussian rules, plain, antithetic and Sobol, a call, a put, a binary and a smile, on
  Black-Scholes and Kou, to 1e-10; the price without derivatives; a third derivative with nested ForwardDiff; the bridge of
  the American put; a payoff of the user with a dual maturity (#136); no weight below `floatmin` in Float32 and Float64 (#77).
- `stratified.jl` (#103): `VibratoMonteCarloStratified`: the strata have equal mass under the design density (a fine
  trapezoid), the mean over seeds against Gauss-Legendre and `blsbin` within 5 standard errors (value, delta, gamma, vega,
  volga; a call, a binary and a digital window without `singular_points`; three `alpha`), the same on six models and three
  samplings on the same outer paths, a gamma variance below 0.4 of Sobol's (measured 0.06-0.12), the AD backends on the same
  seed, smiles against their options, seeds, validation, `CudaMode` refused.
- `smiles.jl`: European and binary smiles through `Vibrato`, `VibratoSaltando` and `PureLRM`: every entry against the
  option priced alone on the same seed, a binary smile against `blsbin`.
- `constants.jl` (#128): the list of `src/constants.jl` and its exceptions against the marks of ChainRules and the rules of the Enzyme and
  Mooncake extensions. Seconds.
- `mooncake.jl`: reverse gradients of a BS binary (Gauss-Legendre and stratified samples), of `VibratoSaltando` on VG (with `κ` and `T`) and
  of an American put on Heston with random inner samples against ForwardDiff,
  forward gradient of the FFT `Vibrato` on VG against hyper duals (ForwardDiff against them too). Compiling the rules
  takes minutes, so it has few paths and few cases.
- `enzyme.jl` (#97): forward and reverse gradients against ForwardDiff on a BS binary, `VibratoSaltando` on VG (with `κ` and
  `T`), the FFT `PureLRM` and the American put (Black-Scholes, Heston, Kou), and two Hessians. About 3 min, all of it compilation.
- `zygote.jl` (#97): `PureLRM` on every inner rule, a smile, the FFT density and a Hessian against ForwardDiff; the methods
  with paths throw our `ArgumentError`. About 1 min.
- `hessians.jl` (#96): ReverseDiff and Mooncake (its `prepare_hessian_cache`) against `ForwardDiff.hessian`, and `v_mod` through
  DifferentiationInterface, which differentiates Mooncake's gradient (D-011). About 5 min.
- `check/accuracy.jl`: checks against Lewis. **Opt-in** (`VIBRATO_TEST_ACCURACY=true`): `1e-3` for the deterministic
  `PureLRM` cases, the mean and spread over 16 seeds for `VibratoSaltando` (#34, `references/method_limits.md`).
- `examples.jl`: README.md is up to date with the examples (`etc/readme.jl` copies `examples/<name>.jl` between
  `<!-- BEGIN examples/<name>.jl -->` and `<!-- END ... -->`: GitHub cannot include a file, so after changing an example
  run `julia etc/readme.jl`), and `examples/hello_world.jl` runs and matches `blsprice`.
- `error_estimates.jl` (#76): `variance` against the spread of the price over 200 seeds, the coverage of `confinter` against
  `blsprice`, smiles against single options, Float32, and the refused cases.
- `rate_curves.jl` (#68): every European method with a rate curve and a dividend curve equals, on the same seed, the
  constant rates with the same integrals at `T` (rtol 1e-8); Heston's Vibrato and the American methods throw
  `ArgumentError` with curves.
- `quality.jl`: Aqua (`Aqua.test_all`), `@inferred` on every pricer family, the execution mode of the methods
  (`execution_mode`, `with_mode`, batched modes refused), the input validation (`ArgumentError` from the
  inner-integration constructors and for an inner rule other than `VibratoMonteCarloAnalytic` on the FFT density, `DomainError` for `T <= 0` in the Heston simulations), and Float32 prices from Float32
  models.
- `cuda/runtests.jl`: GPU tests, **opt-in** and in their own project (`test/cuda/Project.toml`, with `[sources]` for the
  package, Julia ≥ 1.11), so CI neither downloads nor compiles CUDA. With `CUDA.allowscalar(false)`: the device inner
  integration against the host one on the same `mu` (≤ 4e-11), the GPU Heston paths against FinancialMonteCarlo's GPU
  Heston (1.4e-8, the variance floors differ), `G_T` of plain MC drawn on the device (its distribution function at the
  deciles within 4 standard errors, reproducible with `set_seed!`, the weight of `κ` and `T` against the host on the same
  draws), antithetic VG/NIG on the same `G_T` as the host (1e-15, halves paired as `path_sides`), the last jumps on the
  device against the old per path algorithm (the jumps of the same `JumpList` added to a host copy of each row in time
  order, 1e-15), the FFT density on the device (the FFTs within 2.1e-15, the integration of the same paths on the same
  law within 1.2e-13 on values and 1.1e-12 on gammas, `PureLRM` against the host to 1e-9, a nested ForwardDiff Hessian
  of the FFT `Vibrato` against hyper duals, Kou and NIG against Lewis), the CURAND estimators against references
  (tolerances twice the worst of 6 seeds, VG and NIG with the device `G_T` among them), nested ForwardDiff on the device
  against hyper duals, `variance` and `confinter` from
  device paths against the host's within the Monte Carlo error (#76), American options (`bridge_step` and `step_payoffs` against the host on the same paths and laws,
  the BS and Heston put against the host pricer, the Kou call without dividends against the European Lewis price) and
  `PureLRM` against the host (Black-Scholes 1e-15 with a quadrature, Heston through the FFT density 4.2e-10, with a
  nested ForwardDiff Hessian).
- `cuda/timings.jl`: not a test, the GPU timings of the parts moved by #51 (`references/gpu.md`).

## Seeds and tolerances

The suite uses fixed seeds (`set_seed!`), so results are deterministic for a given Julia version. The seeded
MersenneTwister stream may change with the Julia version, so calibrate a tolerance on the spread over several seeds
(`MonteCarloConfiguration(Nsim, Nstep; seed = seed)`), not on one run. If a numerics change trips one, check the error
size before loosening it.

Known package bugs are pinned with `@test_broken`, which turns into an error once a bug is fixed. That is the signal to
change it to `@test`. There is none now.
