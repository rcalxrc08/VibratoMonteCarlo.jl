abstract type AbstractVibrato end
using FinancialToolbox

# Whether the code is being differentiated by a back-end that sees plain floats, a constant for the compiler, false here:
# the extensions of Enzyme and Mooncake make it true in the code that they compile, and only there (#97).
differentiates_floats(::Any) = false

# The value of a number without its derivatives, every AD number type, zero derivative in reverse mode: the function of
# FinancialToolbox (FinancialToolbox#81), except on the floats that Enzyme and Mooncake differentiate. Its identity on
# floats is optimized away before their rule is looked for, by Enzyme on Julia 1.10 and 1.11 (#97) and by Mooncake at
# second order (#96), and the derivative goes through, without an error.
innermost_value(x) = PrimalValues.innermost_value(x)
innermost_value(x::Base.IEEEFloat) = differentiates_floats(nothing) ? detached_value(x) : PrimalValues.innermost_value(x)
# x itself, through an xor with a zero that the compiler cannot know: the call stays, with its rule in the extensions.
const ZERO_BITS = Ref(0x0000000000000000)
@noinline detached_value(x::T) where {T <: Base.IEEEFloat} = reinterpret(T, reinterpret(Unsigned, x) ⊻ (ZERO_BITS[] % Base.uinttype(T)))
# Validation of the inputs (#58): explicit exceptions, never @assert, which throws a generic AssertionError (not to be told
# apart from a bug) and may be disabled. DomainError for a value out of its domain (FinancialCalibrator turns it into an
# infinite loss), ArgumentError for a misconfigured method, checked in its constructor so it fails before any pricing.
check_domain(cond::Bool, value, msg::AbstractString) = cond ? nothing : throw(DomainError(value, msg))
check_argument(cond::Bool, msg::AbstractString) = cond ? nothing : throw(ArgumentError(msg))

"""
    VibratoMonteCarloStandard(Nsim_lrm = 200)

Inner integration by Monte Carlo: `Nsim_lrm` standard normal samples for every outer path, drawn again for each path from
the generator of the `MonteCarloConfiguration`. With `AntitheticMC` they come in antithetic pairs, with `SobolMC`
they are a one dimensional Sobol sequence randomly shifted for every path (Cranley-Patterson). Gaussian inner laws only.
"""
struct VibratoMonteCarloStandard <: AbstractVibrato
    Nsim_lrm::Int
    function VibratoMonteCarloStandard(Nsim_lrm::Int = 200)
        check_argument(Nsim_lrm > 0, "number of inner simulations of VibratoMonteCarloStandard must be positive, got $Nsim_lrm")
        return new(Nsim_lrm)
    end
end

# The inner samples, nodes and grids have the floating point type of the paths (#45), as the normals of FinancialMonteCarlo
# (get_rng_type: Float32 for Float32 paths, Float64 for AD numbers), so that a Float32 model is not promoted to Float64.
rng_type(paths) = typeof(FinancialMonteCarlo.get_rng_type(zero(eltype(paths))))

@noinline function init_lrm_vec(x::VibratoMonteCarloStandard, mcBaseData, paths)
    Z = Array{rng_type(paths)}(undef, x.Nsim_lrm)
    randn!(FinancialMonteCarlo.host_rng(mcBaseData), Z)
    return Z
end

"""
    VibratoMonteCarloAnalytic(Npoints = 200, x_min = -7.0, x_max = 7.0)

Inner integration by the trapezoid rule on a uniform grid of `Npoints` in `[x_min, x_max]`, in standard deviations of
the log increment around its mean. The only inner integration of the FFT density (Lévy processes with `Vibrato` and `PureLRM`).
"""
struct VibratoMonteCarloAnalytic <: AbstractVibrato
    Npoints::Int
    x_min::Float64
    x_max::Float64
    # ±5 standard deviations miss part of the score terms in the upper tail, where a call payoff is large: volga was 3-45% off on VG.
    function VibratoMonteCarloAnalytic(Npoints::Int = 200, x_min::Float64 = -7.0, x_max::Float64 = 7.0)
        check_argument(Npoints > 0, "number of integration points of VibratoMonteCarloAnalytic must be positive, got $Npoints")
        check_argument(x_min < x_max, "grid of VibratoMonteCarloAnalytic must have x_min < x_max, got [$x_min, $x_max]")
        return new(Npoints, x_min, x_max)
    end
end
Base.broadcastable(x::T) where {T <: AbstractVibrato} = Ref(x)

# The uniform grid of VibratoMonteCarloAnalytic, in the floating point type of the paths (#45).
analytic_grid(x::VibratoMonteCarloAnalytic, paths) = (U = rng_type(paths); range(U(x.x_min), length = x.Npoints, stop = U(x.x_max)))

# The nodes and their weights against the standard normal density, trapezoid weights × φ(z) × step / 2 (#69): the same
# for every path, so computed once per price instead of an exp per node and path (#74).
@noinline function init_lrm_vec(x::VibratoMonteCarloAnalytic, ::Any, paths)
    z = analytic_grid(x, paths)
    return collect(z), collect(trapezoid_weights(length(z)) .* exp.(log_density_default.(z)) .* (step(z) / 2))
end

"""
    VibratoMonteCarlo.VibratoMonteCarloGaussHermite(Npoints = 200)

Inner integration by Gauss-Hermite quadrature on `Npoints` nodes, Gaussian inner laws only. It converges slowly across the
kink or the jump of a payoff: prefer `VibratoMonteCarloGaussLegendre`.
"""
struct VibratoMonteCarloGaussHermite <: AbstractVibrato
    Npoints::Int
    function VibratoMonteCarloGaussHermite(Npoints::Int = 200)
        check_argument(Npoints > 0, "number of integration points of VibratoMonteCarloGaussHermite must be positive, got $Npoints")
        return new(Npoints)
    end
end

@noinline init_lrm_vec(x::VibratoMonteCarloGaussHermite, ::Any, paths) = map(v -> convert(Vector{rng_type(paths)}, v), gausshermite(x.Npoints))

# Gauss-Legendre in the standardized variable, on [-GAUSS_LEGENDRE_Z, GAUSS_LEGENDRE_Z + sigma] split at the payoff singular points
# (singular_points), with Npoints nodes per piece. Every piece has a smooth integrand, so the rule converges exponentially:
# Gauss-Hermite instead converges slowly across the kink or the jump of the payoff.
"""
    VibratoMonteCarloGaussLegendre(Npoints = 32)

Inner integration by Gauss-Legendre quadrature on `[-8.5, 8.5 + σ]` standard deviations, split at the singular points of
the payoff (the strikes) with `Npoints` nodes on each piece. Every piece has a smooth integrand, so the rule converges
exponentially. With the default 32 nodes the price is within 1e-10 of its converged value, and its first, second and third
derivatives within 1e-8, 1e-6 and 1e-5 (relative), far below any Monte Carlo error; ask for 48 nodes for results down to
rounding (about 1e-14 per path). Gaussian inner laws only (Black and Scholes, Heston, `VibratoSaltando`, `PureLRM`
on Black and Scholes, American options on Black and Scholes).
"""
struct VibratoMonteCarloGaussLegendre <: AbstractVibrato
    Npoints::Int
    function VibratoMonteCarloGaussLegendre(Npoints::Int = 32)
        check_argument(Npoints > 0, "number of integration points of VibratoMonteCarloGaussLegendre must be positive, got $Npoints")
        return new(Npoints)
    end
end
# The Gaussian mass beyond ±GAUSS_LEGENDRE_Z standard deviations is below 1e-16.
const GAUSS_LEGENDRE_Z = 8.5

# Nodes and weights on [-1, 1].
@noinline init_lrm_vec(x::VibratoMonteCarloGaussLegendre, ::Any, paths) = map(v -> convert(Vector{rng_type(paths)}, v), gausslegendre(x.Npoints))

get_unique_maturity(euopt) = euopt.T

# GPU (FinancialMonteCarlo.CudaMode, with `using CUDA`): FinancialMonteCarlo simulates on the device, the inner integration
# runs there too (lrm_paths, aug_paths), and only the regressions of American options take the values of the paths to
# the host. Every transfer is one copy of a whole array, so no GPU array is indexed by scalars. AbstractCudaMode exists
# without CUDA, so no extension is needed.
const CudaConfig = FinancialMonteCarlo.MonteCarloConfiguration{<:FinancialMonteCarlo.AbstractSampling, <:FinancialMonteCarlo.AbstractCudaMode}
to_host(x::Array) = x
to_host(x::AbstractArray) = Array(x)
# x on the device of the mode of the configuration (CuArray with the element type kept, or Array).
on_device(mcBaseData, mcProcess, x) = FinancialMonteCarlo.to_mode(x, mcBaseData.mode)
# Standard normals in place: from the host generator, or from CURAND for a CuArray (FinancialMonteCarlo's CUDA extension,
# seeded by set_seed!).
normals!(mcBaseData, e) = FinancialMonteCarlo.draw_normals!(e, mcBaseData)
# Mean over the paths of lrm_paths: a vector (of vectors for a smile on the CPU), or a matrix with one column per option.
path_mean(x::AbstractVector) = mean(x)
path_mean(x::AbstractMatrix) = vec(to_host(mean(x; dims = 1)))

# log E[exp(X_1)] of the driftless log price, from the characteristic exponent of FinancialFFT: the risk neutral drift of
# log S is r - d - drift_correction (σ² / 2 for Black-Scholes, ψ for VG and NIG, σ² / 2 + λ E[e^J - 1] with jumps).
drift_correction(mcProcess) = FinancialFFT.characteristic_exponent_i(1, mcProcess)

# Rates and dividends are numbers or FinancialMonteCarlo curves (a ZeroRateCurve, a dividend Curve, their difference
# r - d) (#68): a price needs only integrals of them over intervals, exact for both. With numbers these are the
# constant-rate formulas, so the prices of constant rates do not change.
interval_integral(x::Number, t0, t1) = x * (t1 - t0)
interval_integral(x, t0, t1) = FinancialMonteCarlo.integral(x, t1) - FinancialMonteCarlo.integral(x, t0)
# log price plus the drift integral over [t0, t1] (fused for a number drift)
@muladd add_drift(x, drift::Number, t0, t1) = x + drift * (t1 - t0)
add_drift(x, drift, t0, t1) = x + interval_integral(drift, t0, t1)
discount_factor(r::Number, t) = exp(-r * t)
discount_factor(r, t) = exp(-FinancialMonteCarlo.integral(r, t))
# The constant rate with the same integral over [t0, t1]: what blsprice and blsbin take for the step from t0 to t1.
mean_rate(x::Number, _, _) = x
mean_rate(x, t0, t1) = interval_integral(x, t0, t1) / (t1 - t0)
# A Brownian motion σ W_t + ∫₀ᵗ drift on the grid of mcBaseData up to T, written in X: FinancialMonteCarlo's
# BrownianMotion takes a number as drift; with a curve, the driftless motion plus the integral of the drift at the grid
# times (on the device of X).
drifted_brownian!(X, σ, drift::Number, mcBaseData, T) = FinancialMonteCarlo.simulate!(X, BrownianMotion(σ, drift), mcBaseData, T)
function drifted_brownian!(X, σ, drift, mcBaseData, T)
    FinancialMonteCarlo.simulate!(X, BrownianMotion(σ, zero(σ)), mcBaseData, T)
    dt = T / mcBaseData.Nstep
    X .+= transpose(on_device(mcBaseData, nothing, [FinancialMonteCarlo.integral(drift, (j - 1) * dt) for j = 1:(mcBaseData.Nstep+1)]))
    return nothing
end
drifted_brownian(σ, drift::Number, mcBaseData, T) = FinancialMonteCarlo.simulate(BrownianMotion(σ, drift), mcBaseData, T)
function drifted_brownian(σ, drift, mcBaseData, T)
    X = FinancialMonteCarlo.simulate(BrownianMotion(σ, zero(σ)), mcBaseData, T)
    dt = T / mcBaseData.Nstep
    return X .+ transpose(on_device(mcBaseData, nothing, [FinancialMonteCarlo.integral(drift, (j - 1) * dt) for j = 1:(mcBaseData.Nstep+1)]))
end
# Paths that read only constant rates (Heston's own simulation, the frozen laws of American options) refuse curves
# explicitly, rather than with a MethodError deep inside (#68).
constant_rate(x::Number, _) = x
constant_rate(x, what) = throw(ArgumentError("$what supports constant rates and dividends only, not curves (#68)"))

function analytic_pricer(S_jump, eu_opt::EuropeanOption, r, T, T_jump, σ, d, drift_rn)
    blsprice(S_jump, eu_opt.K, r, T - T_jump, σ, d + drift_rn)
end
function analytic_pricer(S_jump, eu_opt::BinaryEuropeanOption, r, T, T_jump, σ, d, drift_rn)
    blsbin(S_jump, eu_opt.K, r, T - T_jump, σ, d + drift_rn)
end

# The seeding of every pricer, first. seed_paths! is the one of the methods that simulate paths: a function of its own,
# so that Zygote, which does not support the mutation of the paths, stops there with a clear error (chain_rules.jl, #97).
# This function, init_lrm_vec and draw_subordinator are never inlined, so that Mooncake finds their rules at second order.
@noinline set_seed!(mc) = FinancialMonteCarlo.set_seed!(mc)
seed_paths!(mc) = set_seed!(mc)
