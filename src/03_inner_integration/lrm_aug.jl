using FinancialFFT, LinearAlgebra

# The law of one step of the log price for the processes without a closed form density: the FFT density of FinancialFFT
# (FFTDensityInverter), with the mean and the standard deviation of the log increment, values only, used to place the
# integration grid. The density does not depend on S_t: the density of log(S_{t+dt}) given S_t is f(x - log(S_t)).
struct FFTStepLaw{D, F}
    density::D
    mean::F
    std::F
end

function fft_step_law(f::FinancialFFT.FFTDensity)
    # The grid of FinancialFFT is a constant for differentiation (Chernoff range), so a and dx carry no derivative.
    m, s = grid_moments(f)
    return FFTStepLaw(f, m, s)
end
# the mean and the standard deviation of a density on a grid, values only: the whole of it is a constant (constants.jl)
function grid_moments(f)
    values, dx = innermost_value.(f.values), innermost_value(f.dx)
    x = range(innermost_value(f.a), step = dx, length = length(values))
    w = values .* dx
    m = sum(x .* w)
    s = sqrt(sum(@. (x - m)^2 * w))
    return m, s
end
# The density is computed in the mode of the configuration: on the GPU in CudaMode, where it stays.
fft_step_law(mcProcess, und, rfCurve, T, mode = FinancialMonteCarlo.SerialMode()) = fft_step_law(FinancialFFT.density(mcProcess, und, rfCurve, FinancialMonteCarlo.with_mode(FFTDensityInverter(), mode), T))
# The zero rate for the law of the step [t0, t1], which FinancialFFT computes from 0 to t1 - t0 with the model's dividend:
# with curves, the constant rate whose drift over the step, net of the dividend from 0 to t1 - t0, is the drift r - d of
# the step itself (#68); with numbers the rate as it is.
step_zero_rate(rfCurve, und, t0, t1) = step_zero_rate(rfCurve.r, FinancialMonteCarlo.dividend(und), rfCurve, t0, t1)
step_zero_rate(::Number, ::Number, rfCurve, _, _) = rfCurve
function step_zero_rate(r, d, rfCurve, t0, t1)
    Δ = t1 - t0
    return ZeroRate((interval_integral(r - d, t0, t1) + interval_integral(d, zero(Δ), Δ)) / Δ)
end
# The same law with values only: the regressions of the American options see no derivative.
value_law(f::FinancialFFT.FFTDensity) = fft_step_law(FinancialFFT.FFTDensity(innermost_value.(f.values), innermost_value(f.a), innermost_value(f.b), innermost_value(f.dx)))

# The inner rules of the FFT density: checked by the pricers before they simulate the paths and compute the density (#83).
# The method alone cannot check it in its constructor, where the process is not known.
check_fft_rule(::VibratoMonteCarloAnalytic, mcProcess) = nothing
check_fft_rule(vb_mc, mcProcess) = throw(ArgumentError("the density of $(nameof(typeof(mcProcess))) comes from the FFT here, which takes VibratoMonteCarloAnalytic as inner integration only, not $(nameof(typeof(vb_mc)))."))

# The density of the step at the nodes, tabulated once per price: the nodes are x_i = log(S_t) + y_i in values,
# y_i = mean + std z_i with z_i the uniform grid of the rule in standard deviations, so the density f(y_i) is the same on
# every path. What changes with the path is the payoff at x_i and the derivatives that log(S_t) carries: with
# δ = log(S_t) - its value, of value zero, the density at the node is f(y_i - δ), and the interpolant of FinancialFFT is a cubic
# on each cell of its grid, hence f(y_i - δ) = Σ_{k ≤ 3} f_k(y_i) δ^k exactly, at every order of derivatives.
#
# The weight of a node is value(f) v_mod(log f) = f, so with the baseline b the integral of a path is
#     Σ_i w_i ((p_i - b) f(y_i - δ) + b value(f(y_i))) = Σ_k δ^k (Σ_i p_i F_ki - b Σ_i F_ki) + b value(Σ_i F_0i),
# F_ki = w_i f_k(y_i): the payoffs p_i are values, the derivatives of the parameters are in the table and those of S_t in δ.
struct DensityNodes{V, W <: Tuple, T <: Tuple, F}
    growth::V    # exp(y_i): the price at the node over S_t
    weights::W   # the vectors F_k, k = 0, 1, ...
    totals::T    # Σ_i F_ki
    centre::F    # exp(mean), the price at the centre over S_t, for the baseline
end

function DensityNodes(law::FFTStepLaw, mc::VibratoMonteCarloAnalytic, St)
    f = law.density
    y, half_step = density_grid(law, mc)
    trapezoid = trapezoid_weights(mc.Npoints)
    nodes = map((y_i, w_i) -> node_density(f, y_i, w_i * half_step), y, trapezoid)
    weights = map(k -> map(node -> node[k], nodes), shift_powers(derivative_order(St)))
    return DensityNodes(exp.(y), weights, map(sum, weights), exp(law.mean))
end
# The nodes and half their step, values only: constants for the back-ends that differentiate floats (#97).
function density_grid(law, mc)
    z = analytic_grid(mc, law.mean)
    return collect(@. law.mean + law.std * z), law.std * step(z) / 2
end
# The powers of δ that a path needs, plus one: the first without derivatives on S_t, all four when the order is unknown.
shift_powers(::Nothing) = (1, 2, 3, 4)
shift_powers(order::Int) = order == 0 ? (1,) : order == 1 ? (1, 2) : order == 2 ? (1, 2, 3) : (1, 2, 3, 4)

# w f_k(y), k = 0, ..., 3, the coefficients of f(y - δ) in δ: FinancialFFT's cubic through four nodes of the density grid
# around y, in powers of its position t in the cell, expanded there. Outside the range of the density, and where the
# cubic is below eps, the density is the constant eps (the floor that keeps a logarithm finite), without derivatives.
@muladd function node_density(f::FinancialFFT.FFTDensity, y, w)
    v = f.values
    i, t, h, in_range = density_cell(f, y)
    v_m1, v_0, v_1, v_2 = v[i], v[i+1], v[i+2], v[i+3]
    c_1 = v_1 - v_0 / 2 - v_m1 / 3 - v_2 / 6
    c_2 = (v_m1 + v_1) / 2 - v_0
    c_3 = (v_2 - v_m1) / 6 + (v_0 - v_1) / 2
    f_0 = v_0 + t * (c_1 + t * (c_2 + t * c_3))
    f_1 = c_1 + t * (2 * c_2 + 3 * t * c_3)
    f_2 = c_2 + 3 * t * c_3
    floor_value = eps_value(f_0)
    inside = in_range & (innermost_value(f_0) >= floor_value)
    return map((c, w_k) -> ifelse(inside, w_k * c, zero(c)), (f_0, f_1, f_2, c_3), (w, w * h, w * h^2, w * h^3)) .+ (ifelse(inside, zero(w), w * floor_value), zero(w), zero(w), zero(w))
end

# The cell of the density grid that holds y: its first node, the position in it, the derivative of the position with
# respect to δ and whether y is in the range of the density. Values only, constants for Zygote (chain_rules.jl).
function density_cell(f, y)
    a, b, dx = innermost_value(f.a), innermost_value(f.b), innermost_value(f.dx)
    s = (clamp(y, a, b) - a) / dx
    i = clamp(floor(Int, s), 1, length(f.values) - 3)
    return i, s - i, -inv(dx), a <= y <= b
end

# The payoffs of a path at its nodes, values only.
function node_payoffs!(p, growth, St, option)
    @inbounds @simd for i in eachindex(p, growth)
        p[i] = payout_s(St * growth[i], option)
    end
    return p
end
# A new vector for the back-ends that differentiate floats, which keep it for the reverse pass.
node_payoffs(growth, St, option) = node_payoffs!(similar(growth), growth, St, option)

# Σ_i p_i F_i, p floats
weighted_sum(p, F::AbstractVector{<:AbstractFloat}) = dot(p, F)
function weighted_sum(p, F)
    total = zero(eltype(F)) * zero(eltype(p))
    @inbounds @simd for i in eachindex(p, F)
        total = muladd(p[i], F[i], total)
    end
    return total
end

# The inner integral of one path, given the payoffs at its nodes.
function density_integral(nodes::DensityNodes, p, St, option)
    baseline = payout_s(innermost_value(St) * nodes.centre, option)
    sums = map(F -> weighted_sum(p, F), nodes.weights)
    log_St = log(St)
    return first(sums) - baseline * derivative_part(first(nodes.totals)) + shift_sum(derivative_part(log_St), baseline, Base.tail(sums), Base.tail(nodes.totals))
end
# Σ_{k ≥ 1} δ^k (sums_k - b totals_k)
shift_sum(δ, baseline, ::Tuple{}, ::Tuple{}) = false
@muladd shift_sum(δ, baseline, sums::Tuple, totals::Tuple) = δ * (first(sums) - baseline * first(totals) + shift_sum(δ, baseline, Base.tail(sums), Base.tail(totals)))
density_integral(nodes::DensityNodes, St, option) = density_integral(nodes, node_payoffs(nodes.growth, innermost_value(St), option), St, option)

# The inner integrals of the paths S_end on the host: a vector, or a matrix of paths × strikes for a smile, as on the device.
aug_paths(law, option, vb_mc, S_end, mcBaseData) = host_density_paths(DensityNodes(law, vb_mc, first(S_end)), option, S_end)
host_density_paths(nodes, option, S_end) = map(St -> density_integral(nodes, St, option), S_end)
host_density_paths(nodes, smile::FinancialMonteCarlo.AbstractSmile, S_end) = [density_integral(nodes, St, strike) for St in S_end, strike in option_strikes(smile)]

# On the GPU the density and the paths are on the device: the same trapezoid on a matrix of paths × nodes, evaluated with
# FinancialFFT.density_values (broadcasts and gathers) and reduced along the nodes, as lrm_paths does for the Gaussian
# laws. A smile gives one column per option. density_values builds about ten arrays of the size of the matrix, so the
# paths go in blocks of AUG_BLOCK_NODES nodes (32 MB per array with hyper duals), which keeps the memory bounded.
const AUG_BLOCK_NODES = 2^20
# One point (PureLRM, #84): the scalar S0, on the host or broadcast against the row of nodes on the device.
aug_point(law, option, vb_mc, St::Number, mcBaseData) = host_density_point(DensityNodes(law, vb_mc, St), option, St)
host_density_point(nodes, option, St) = density_integral(nodes, St, option)
host_density_point(nodes, smile::FinancialMonteCarlo.AbstractSmile, St) = map_strikes(strike -> density_integral(nodes, St, strike), smile)
function aug_point(law::FFTStepLaw, option, mc::VibratoMonteCarloAnalytic, St::Number, mcBaseData::CudaConfig)
    z = analytic_grid(mc, St)
    trapezoid = trapezoid_weights(mc.Npoints) .* (law.std * step(z) / 2)
    return point_of(aug_block(law, option, device_row(mcBaseData, St, z), device_row(mcBaseData, St, trapezoid), St))
end
function aug_paths(law::FFTStepLaw, option, mc::VibratoMonteCarloAnalytic, S_end::AbstractVector, ::CudaConfig)
    z = analytic_grid(mc, S_end)
    # trapezoid: weights 1, 2, ..., 2, 1 times dx / 2, with dx = std * step(z)
    trapezoid = trapezoid_weights(mc.Npoints) .* (law.std * step(z) / 2)
    z_row = node_row(S_end, z)
    w_row = node_row(S_end, trapezoid)
    block = max(1, div(AUG_BLOCK_NODES, mc.Npoints))
    blocks = [aug_block(law, option, z_row, w_row, view(S_end, paths)) for paths in Iterators.partition(eachindex(S_end), block)]
    # reduce(vcat) of matrices (a smile) is not inferred: the blocks stacked are of the type of a block (#81)
    return reduce(vcat, blocks)::eltype(blocks)
end
function aug_block(law::FFTStepLaw, option, z_row, w_row, St)
    log_St = log.(St)
    centre = @. innermost_value(log_St) + law.mean
    x = @muladd @. centre + law.std * z_row
    dens = FinancialFFT.density_values(law.density, x .- log_St)
    return aug_columns(x, centre, dens, w_row, option)
end
aug_columns(x, centre, dens, w_row, option) = (density_eps = eps_value(zero(eltype(dens))); sum_nodes(@. aug_integrand(x, centre, dens, density_eps, option) * w_row))
aug_columns(x, centre, dens, w_row, smile::FinancialMonteCarlo.AbstractSmile) = reduce(hcat, map_strikes(strike -> aug_columns(x, centre, dens, w_row, strike), smile))
# The density floored at eps (a float), in the type of the density: max(::Hyper, ::Float64) returns either argument
# unconverted, so it is not inferred (#52), and a broadcast on the GPU needs a concrete type.
floor_density(dens, density_eps) = ifelse(innermost_value(dens) < density_eps, zero(dens) + density_eps, dens)
# The integrand of one node: the density floored at eps, the baseline at the centre.
function aug_integrand(x, centre, dens, density_eps, option)
    density_val = floor_density(dens, density_eps)
    return innermost_value(density_val) * integrand_lrm_base(x, log(density_val), option, payout_f(centre, option))
end
