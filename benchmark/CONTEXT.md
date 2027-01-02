# Benchmarks

The suite that AirspeedVelocity.jl compares on every pull request (D-017), and the studies behind two decisions.

## Inputs

| Load | Why |
|:--|:--|
| `benchmarks.jl` | `SUITE[case][task]`, on the public API: every inner rule and every kind of last step, in `Float64` and `Float32`; gradients with ForwardDiff, second derivatives with hyper dual numbers; the Greeks of a binary option with Mooncake, Zygote and Enzyme too |
| `stratified.jl` | `VibratoMonteCarloStratified` against every other inner integration at fixed global RMSE, one model and input per run (#103, D-010); an optional third argument writes the raw numbers to a CSV |
| `gauss_legendre_nodes.jl` | the quadrature error of `VibratoMonteCarloGaussLegendre(n)` against 128 nodes on the same paths, orders 0 to 3 (#106, D-012); not a timing, writes its cases to the CSV given as argument |
| `Project.toml` | the environment of the three; a FinancialMonteCarlo compat bump goes here too |
| `references/gpu.md` | the GPU timings live in `test/cuda/timings.jl`, not here |

## Process

- **On a pull request** (`.github/workflows/Benchmark.yml`, the same file in every package of the author) AirspeedVelocity runs the suite of the branch
  on master and on the branch, one process each, and keeps one comment. The ratio is master over the branch: above one, the branch is faster. Against any other version, by hand:
  `gh workflow run Benchmark.yml --ref <branch> -f base=v0.10.2`, tables in the summary of the job.
- **A ratio beyond 20%** is measured again before it is believed: a version is one process on a shared runner, and processes differ by up to a third on
  the same code (rcalxrc08/FinancialFFT.jl#162). A wide ± is noise by itself (2.01 ± 2.7 on the same code, FinancialClosedForms.jl#13). Locally `ab_bench.py` of the kaimon-workflow tools runs the same suite, or a part of it, on
  two versions in alternating fresh processes.
- On a breaking release keep the previous version in the package's own `[compat]` of `Project.toml` here: AirspeedVelocity installs both versions in it.
- **A row has a reason** (D-020): it measures a path of the package that no other row measures, or a use in a package that depends on this one. At most some MB a call where it can be, or
  the garbage collector decides the time. A new row replaces one that always moved with another: `bench_history.py` of the kaimon-workflow tools reads the comments of the past pull requests.
- The studies run by hand, one per fresh process: say the machine and the Julia version of a number that goes into a reference or the docs.

## Outputs

The comment of the pull request; the numbers of the references, copied by hand.
