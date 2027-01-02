# Status

_What is in flight. Layer 4: volatile, rewritten freely; GitHub issues are the source of truth, this file is the index
an agent reads first._ Updated: 2027-01-02

## Current focus

0.10.7 (2027-01-02, not released yet), #147 (D-021): gradients of `Vibrato` and `VibratoSaltando` with Mooncake and Enzyme about 10 times faster, the bridge of American options included.

CI (2027-01-02): the tests run in three parallel jobs, the lines of `files` in `.github/workflows/CI.yml`, and the benchmark suite has a row for each path (D-020), binary options and the reverse modes included.

Documentation reviewed and redesigned (2027-01-01, #143): it starts from what the package does and similar ones do not, the Greeks of binary options at any order and models with jumps. The choices are in `references/docs_design.md`. Code: nothing unreleased. Open for a user: #54, a binary option with the density on a grid.

Checked against the notes on automatic differentiation (2026-12-28, released in 0.10.6 on 2026-12-29, LocalRegistry): the last products and sums without `muladd` (the nodes of the smile, the sums of the paths, the drifts of the last step), and the
tests need Zygote 0.7.19 and Enzyme 0.13.222, the lower bounds that those notes give.

0.10.5 (2026-12-28, LocalRegistry): HyperDualNumbers 5, next to 4.2: it removes `hyper`, `eps1` and the other old names; the code has `Hyper`, `epsilon1`, `epsilon2` and `epsilon12`, which are in both.

0.10.4 (2026-12-28, LocalRegistry): #136 (PR #137, D-019): wrong prices with a `Dual` or `Hyper` maturity on processors with AVX-512, American options on Heston
and payoffs of the user on `vanilla_payout`: `@simd ivdep` over a payoff that is not inferred. Fixed; reported as JuliaLang/julia#66221.

0.10.4: Julia 1.10 dropped (the author's choice, 2026-12-27): the compat floor is 1.11, CI runs Julia 1.

0.10.4: #128 (PR #131, D-018): one list of the constants for differentiation, `src/constants.jl`, for ChainRules, Enzyme and
Mooncake. Mooncake gradients take 0.23-0.94 of the time, Enzyme's reverse mode works on American options on Heston and Kou. GPU suite 197 of 197 (MX150).

0.10.3 (2026-12-26, LocalRegistry), on FinancialMonteCarlo 0.13 (its #147, #140): a `BrownianMotion` takes a curve as drift, so `drifted_brownian` and
`drifted_brownian!` are gone; `AbstractCudaMode` is `CudaMode`, and the engines are not exported.
CUDA suite 197 of 197 (MX150), the paths with a rate curve included.

0.10.2 (2026-12-25, LocalRegistry), FinancialMonteCarlo.jl#145 (PR #120): the FFT density of the last step (`Vibrato`, European and American) takes a `LevyProcess` of FinancialMonteCarlo
0.12.4, any other model but Black–Scholes and Heston throws; nothing here dispatches on `ItoProcess` any more.

Benchmarks on AirspeedVelocity.jl (2026-12-24, D-017): `bench/` is now `benchmark/`, `pricers.jl` its suite, compared with master in a
comment on every pull request, the same workflow in every package of the author.

0.10.1 (2026-12-23, LocalRegistry): FinancialMonteCarlo's pricing plans (its #94, PR #115) tested and documented with these methods,
through the generic plan (D-015), and the performance on the host below (PR #116). Needs FinancialMonteCarlo 0.12.2. GPU
suite 197/197 with FinancialMonteCarlo 0.12.2 and FinancialFFT 0.11.4. Specialised plans, that keep the paths or the density of the last step: #114.

Performance on the host (2026-12-23, D-016, 0.10.1): the Gaussian inner rules
and the bridge of the American options sum payoff moments over blocks of paths, the FFT density is tabulated once per
price. Gauss-Legendre 0.3 of the time, 0.15 in Float32 (#77), FFT density 0.15, American 0.1-0.4; `PureLRM` unchanged.
Fixed on the way: the closed forms (`Conditional`, `ConditionalSaltando`) priced a put as a call. Since 0.10.1,
on the host a price of `Float32` inputs that carry derivatives is `Float32` now, it was `Float64`; on the device it still is
`Float64`. Not touched: the simulation of the whole matrix of paths
(FinancialMonteCarlo#28), now most of the cheap cases.

0.10.0 (2026-12-22, LocalRegistry): #76 (European methods), #83, #99 below.

0.9.0 (2026-12-22, LocalRegistry): #103, #97, #96, #106 below, HyperDualNumbers 4.2, FinancialToolbox 0.8.10. GPU suite 149/149.

#76 (2026-12-22, 0.10.0): `variance` and `confinter` for the European methods that simulate paths, on the values that
`pricer` averages (`reduce_paths`). Open: American options, `PureLRM` with random inner draws, the error of the Greeks.

#103 (2026-12-22): `VibratoMonteCarloStratified`, score-adapted strata for the Gaussian inner integration, experimental and
not exported (D-010). Open: a rule for its best inner count, which goes from 2 to 512; the GPU.

#106 (2026-12-22, D-012): Gauss-Legendre takes 32 nodes by default instead of 48; 24 were not enough on third derivatives nor on
second ones at 1e-4.

#97 and #96 (2026-12-22): Enzyme (every method, forward and reverse, Hessians) and Zygote (`PureLRM`, a clear error on the
rest) no longer drop the score terms (D-011). Mooncake's own Hessians are exact, `DifferentiationInterface.hessian` with
Mooncake is not (`references/autodiff.md`). The value that stops the derivatives of floats is FinancialToolbox's from 0.8.10
(FinancialToolbox#120): the copy of this package is gone; Enzyme inside a CUDA kernel is still wrong (FinancialToolbox#121).

#83 (2026-12-22, 0.10.0): the FFT density with an inner rule other than `VibratoMonteCarloAnalytic` throws an `ArgumentError`
before the paths (`check_fft_rule`). #33 closed: the mixtures and Bachelier throw one already (`unsupported_model`).

0.8.0 (2026-12-08, LocalRegistry): #89 (Float32 VG/NIG subordinator) and FinancialMonteCarlo 0.11 (compat floor;
its #67 changes the StandardMC jump stream of Kou and Merton).

#89 (2026-12-08): VibratoSaltando on VG and NIG draws G_T in `FinancialMonteCarlo.subordinator_type(law)`
(FinancialMonteCarlo 0.11, compat now 0.11): a Float32 model prices in Float32, host and device; antithetic and Sobol
quantiles from Float64 uniforms, converted. GPU, VG/NIG 400 000 paths x 10 steps: Float32 175-208 -> 56-64 ms, Float64
unchanged (~180 ms). Suite 564/564, GPU 149/149. FinancialMonteCarlo#67 (0.11.0) changed the StandardMC jump stream:
the Kou gamma tolerance with analytic integration is 2e-2 (a seed study: Monte Carlo noise).

Sobol normals (0.7.4, 2026-12-07): FinancialMonteCarlo 0.10.3's `normal_quantiles!` (AS241, FinancialMonteCarlo#96)
in `inner_samples!` and `simulate_with_vol`, which also skips in closed form (`sobol_skip!`, not `Sobol.skip`): Heston
Sobol paths 2^14 x 50 483-500 -> 71-74 ms, Standard inner integration on Sobol 168-172 -> 135-137 ms; StatsFuns dropped.

#87 (0.7.4, 2026-12-06): smiles on shared nodes compute the strike-independent terms (prices, density weights) once
per path; 21-strike smile price 5-7x and ForwardDiff 6-10x faster, Mooncake 2.5-4x, single options unchanged. Found on
the way: PatternVectors#27 (Analytic under Mooncake, fixed in PatternVectors 0.1.12, workaround removed), FinancialMonteCarlo#97 (SobolMC under Mooncake).

0.7.3 (2026-12-01), performance pass: per-path invariants once per path (#78, 0.35-0.90 of the time on
the Gaussian rules), FFT density node by node with AD numbers (#79, 0.51-0.89), smiles on the FFT path inferred (#81),
`PureLRM` with a scalar point (#84), ForwardDiff `v_mod` in closed form (0.78-0.97 of a gradient, 0.84-0.98 of a
hessian). #85 closed 2026-12-10 without a change: `@inline` on the per-node integrand measured, not taken (D-009). Not merged: #77 (below the noise of this laptop; done by D-016); #89 (continues #67) is in 0.8.0. Found: #80 (ReverseDiff Kou saltando fails), #82 (ReverseDiff not inferred), #83 (validation).

#80 (2026-12-13, PR #92): ReverseDiff over `σ`, `r` or `d` of `VibratoSaltando`
and `ConditionalSaltando` on Kou and Merton failed in `last_jumps`, not in `drifted_brownian!`: ReverseDiff's
`fill(::TrackedReal, n)` is a `TrackedArray`, and the jump sums were written into it. Now a `Vector` of the type of the
zero, `fill!`ed; the gradients match ForwardDiff to 3e-15 relative on 48 cases (4 inner rules, call and binary, plain,
antithetic and Sobol); regression test in `test/regressions.jl`.

Separate the device-only code from the host code: files, names, contracts (#75), now that #74 (Standard inner
integration allocations) is closed with the weights fix 698ddbd.

0.7.2 (2026-11-26): compat FinancialFFT 0.10 too (`CosMethod(ε)`, trapezoidal Carr-Madan). 0.7.1 (2026-11-26): compat FinancialFFT 0.8, 0.9 (FinancialFFT 0.9: `LewisMethod(ε)`, the `grid` field).

0.7.0 (2026-11-25, breaking): FinancialMonteCarlo 0.10 and FinancialFFT 0.8 (FinancialMonteCarlo#72): every pricer takes the
underlying after the model, `pricer(model, underlying, zero_rate, method, payoff)`; the internal simulations and laws
(`simulate_with_vol`, `simulate_log_with_jump_times`, `fft_step_law`, `step_zero_rate`, `frozen_laws`) take it too. In the
tests the spot-dependent model helpers return `(model, underlying)` pairs, splatted into the pricers. The opt-in GPU suite
`test/cuda/runtests.jl` passes on 0.7.0 (2026-11-26, MX150, CUDA 6.5.1, Julia 1.13.4, fresh `test/cuda` manifest: 139
passed, 4m46s).

Previous release: 0.6.2 (2026-11-23): rate and dividend curves in every European method (#68), muladd (#62), log_gamma
in Float32 (#70), ChainRulesCore dropped (#71), FinancialFFT 0.7, American pricer in the float type of the model.

#99 (2026-12-22, 0.10.0, D-014): the tests go through the public API, and the two host methods without a caller are deleted. Kept, for a
`singular_points` that returns a vector: `segment_bounds`, `segment_starts`, `segment_ends` of a vector (`lrm.jl`).

## Active work

| Item | Branch | Issue | Next step |
|:--|:--|:--|:--|
| Payoffs that are not inferred under `ivdep` | `claude/dual-maturity` | #136 | review; report the compiler defect to Julia |
| One list of the constants for differentiation | `claude/constants-list` | #128 | review; then the GPU suite |
| Device-only code split | `master` | #75 | list the device-only functions per stage, then move them with their contracts |

## Known issues

| Issue | Symptom | Workaround |
|:--|:--|:--|
| FinancialMonteCarlo#97 | Mooncake fails with `sampling = SobolMC()` (bitcast in `Sobol.next!`) | StandardMC or AntitheticMC |
| #88 | Mooncake in `CudaMode` fails: device broadcasts take the model as a struct (`Ref(mcProcess)` in `simulate_subordinator`), Mooncake threads only arrays and float scalars; the draws pass since FinancialMonteCarlo#68 (master, 2026-12-07) | ForwardDiff on the GPU |
| — | Hessians of the FFT `Vibrato` with Mooncake throw (a foreigncall without a forward rule); `DifferentiationInterface.hessian` with Mooncake throws on simulated Brownian paths | ForwardDiff, ReverseDiff or Enzyme; `Mooncake.prepare_hessian_cache` for the second |
| — | Heston Vibrato and American methods refuse rate or dividend curves (`ArgumentError`, #68) | constant rates |
| #54 | FFT density path: binaries converge only O(dx) | finer grid |
| — | Heston calls and puts, European and American, second derivatives: on the paths whose variance is at the floor they are rounding noise (relative error 1e-3 on the model of the tests, up to 0.2 on one with many such paths; as large before D-016; `references/method_limits.md`). Binaries do not have it | — |
| #28 | FFT vibrato cannot differentiate κ of VG and NIG | — |

## Technical debt and enhancements

- #53 GPU: antithetic G_T of VG/NIG drawn on the host; #59 exact Heston last step; #60 Brownian bridge for barriers.
- #32 λ and T derivatives for Kou/Merton. #38 done 2026-12-03 (Esscher directions, Monte Carlo caveat, links to FinancialFFT.jl `spectral/`, FinancialFFT.jl#49).

## Working notes

Notes of an active initiative go next to this file as `state/YYYY-MM-DD-<topic>.md`; when it ends, what stays true
moves to `references/` or `references/decisions.md` and the note is deleted. Untracked today (none is included by the module):
`fourier_greeks_method.md`, `examples/plot_implied_vol.jl`, `pluto/`.
