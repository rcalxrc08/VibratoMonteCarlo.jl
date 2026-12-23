# Benchmarks

Timing scripts run by hand, not by CI nor the tests.

## Inputs

| Load | Why |
|:--|:--|
| `bench.jl` | `@btime` of `Vibrato`, `VibratoSaltando` and FinancialMonteCarlo's own pricer on Kou and Black–Scholes, hyper dual `S0`, a binary option and a smile of two |
| `pricers.jl` | times of every method by inner rule, payoff and number type (Float64, Float32, gradient, second derivative), on the public API: run it on two versions, alternated in fresh processes, to compare them (D-015); arguments: a group and a CSV |
| `stratified.jl` | `VibratoMonteCarloStratified` against every other inner integration at fixed global RMSE, one model and input per run (#103, D-010); an optional third argument writes the raw numbers to a CSV |
| `gauss_legendre_nodes.jl` | the quadrature error of `VibratoMonteCarloGaussLegendre(n)` against 128 nodes on the same paths, orders 0 to 3 (#106, D-012); not a timing, writes its cases to the CSV given as argument |
| `Project.toml` | its environment: the package is added with `Pkg.develop(path = pwd())`, its compat follows the package's |
| `references/workflows.md` | the command, compat bumps in every sub-environment |
| `references/gpu.md` | the GPU timings live in `test/cuda/timings.jl`, not here |

## Process

Run one benchmark per fresh process; say on which machine and Julia version a number was taken when it goes into a
reference or the docs. A FinancialMonteCarlo compat bump goes into `Project.toml` here too.

## Outputs

Timings printed to the terminal; nothing is written to the repository.
