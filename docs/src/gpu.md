# Use a GPU

Load CUDA.jl and choose `CudaMode()` in the configuration. The paths and the integrals over the last step are then computed on the GPU:

```julia
using CUDA, FinancialMonteCarlo, VibratoMonteCarlo, HyperDualNumbers
mc = MonteCarloConfiguration(100_000, 10; mode = CudaMode())
method = Vibrato(mc, VibratoMonteCarloGaussLegendre())
und = Underlying(Hyper(100.0, 1.0, 1.0, 0.0), 0.01)
model = HestonProcess(0.3, 0.2, 0.0, 1.5, -0.7, 0.04)
pricer(model, und, ZeroRate(0.02), method, BinaryEuropeanOption(1.0, 100.0))
```

- Use HyperDualNumbers or ForwardDiff for the derivatives, also nested. TaylorSeries and ReverseDiff cannot run there
- Use `Float32` for the inputs on a card for laptops or games, which is slow in `Float64`
- `SobolMC` does not run on a GPU

Some steps stay on the CPU, and these cases gain less: the jumps of Kou and Merton, the random time of Variance Gamma and Normal Inverse Gaussian with `AntitheticMC`, and the regressions of an American option.
