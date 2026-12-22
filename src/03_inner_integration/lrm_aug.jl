using FinancialFFT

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
    m, s = grid_moments(innermost_value.(f.values), innermost_value(f.a), innermost_value(f.dx))
    return FFTStepLaw(f, m, s)
end
# the mean and the standard deviation of a density on a grid, values only
function grid_moments(values, a, dx)
    x = range(a, step = dx, length = length(values))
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
value_law(f::FinancialFFT.FFTDensity) = fft_step_law(FinancialFFT.FFTDensity(innermost_value.(f.values), f.a, f.b, f.dx))

# The inner rules of the FFT density: checked by the pricers before they simulate the paths and compute the density (#83).
# The method alone cannot check it in its constructor, where the process is not known.
check_fft_rule(::VibratoMonteCarloAnalytic, mcProcess) = nothing
check_fft_rule(vb_mc, mcProcess) = throw(ArgumentError("the density of $(nameof(typeof(mcProcess))) comes from the FFT here, which takes VibratoMonteCarloAnalytic as inner integration only, not $(nameof(typeof(vb_mc)))."))

# The inner integral of one path. As for Gaussian processes, x_min and x_max are in standard deviations of the log
# increment around its mean, and the grid is built from values only, so it carries no derivative.
# Node by node only when the density or the path carries derivatives (#79): with AD numbers the arrays of density_values
# cost more than the scalar evaluation (ForwardDiff 0.45-0.70, hyper duals 0.75-0.83 of the time), with floats the
# vectorized density_values is faster (the scalar path was 1.15-1.30 times slower).
lrm_interface_aug!(law::FFTStepLaw, eu_opt, mc::VibratoMonteCarloAnalytic, St) = carries_derivatives(first(law.density.values)) || carries_derivatives(St) ? lrm_interface_aug_nodes!(law, eu_opt, mc, St) : lrm_interface_aug_arrays!(law, eu_opt, mc, St)

function lrm_interface_aug_arrays!(law::FFTStepLaw, eu_opt, mc::VibratoMonteCarloAnalytic, St)
    z = analytic_grid(mc, St)
    centre = innermost_value(log(St)) + law.mean
    # a vector, not a range: shifting a range by an AD number makes a range of AD numbers, which TaylorSeries cannot index
    x = collect(centre .+ law.std .* z)
    # FinancialFFT.density_values is vectorized: all the nodes in one call, shifted by log(St) itself, which carries the
    # pathwise derivatives. The density is zero outside its range: the floor keeps the logarithm finite there.
    dens = FinancialFFT.density_values(law.density, x .- log(St))
    density_val = floor_density.(dens, eps_value(first(dens)))
    log_dens = log.(density_val)
    # trapezoid: weights 1, 2, ..., 2, 1 times dx / 2
    return law.std * step(z) * trapezoid_sum(x, density_val, log_dens, trapezoid_weights(mc.Npoints), centre, eu_opt) / 2
end
# The weighted sum of the integrand at the nodes, without an array of its values; a smile shares the density of the path
# and is summed strike by strike (#74).
function trapezoid_sum(x, density_val, log_dens, weights, centre, option)
    baseline = payout_f(centre, option)
    return sum(i -> weights[i] * innermost_value(density_val[i]) * integrand_lrm_base(x[i], log_dens[i], option, baseline), eachindex(x, density_val, log_dens))
end
trapezoid_sum(x, density_val, log_dens, weights, centre, smile::FinancialMonteCarlo.AbstractSmile) = map_strikes(strike -> trapezoid_sum(x, density_val, log_dens, weights, centre, strike), smile)

function lrm_interface_aug_nodes!(law::FFTStepLaw, eu_opt, mc::VibratoMonteCarloAnalytic, St)
    centre = innermost_value(log(St)) + law.mean
    # The nodes are values only (centre and std carry no derivative), a range indexed node by node: never shifted by an AD
    # number as a whole (a range of AD numbers, which TaylorSeries cannot index).
    x, half_step = aug_grid(mc, St, centre, law.std)
    nodes = AugNodes(law.density, x, log(St), eps_value(innermost_value(log(St)) + innermost_value(first(law.density.values))))
    # trapezoid: weights 1, 2, ..., 2, 1 times dx / 2
    return half_step * trapezoid_sum(nodes, trapezoid_weights(mc.Npoints), centre, eu_opt)
end
# The nodes and half their step: constants for the back-ends that differentiate floats, which fail on a range (#97).
function aug_grid(mc, St, centre, std)
    z = analytic_grid(mc, St)
    return centre .+ std .* z, std * step(z) / 2
end

# The density of one path at its nodes, evaluated node by node with the scalar method of FinancialFFT (f(y), the same
# values as density_values): no array per path. Shifted by log(St) itself, which carries the pathwise derivatives; the
# density is zero outside its range, and the floor at eps keeps the logarithm finite there. density_values builds about
# ten arrays of the nodes per path, which were half of the time and 260 MB per price of FFT Vibrato on 10000 paths (#79).
struct AugNodes{D, X, L, E}
    density::D
    x::X
    log_St::L
    density_eps::E
end
function node_density(nodes::AugNodes, i)
    density_val = floor_density(nodes.density(nodes.x[i] - nodes.log_St), nodes.density_eps)
    return density_val, log(density_val)
end
# A smile shares the density of the path: tabulated once, then summed strike by strike (#74).
struct TabulatedNodes{X, V}
    x::X
    values::V
end
node_density(nodes::TabulatedNodes, i) = nodes.values[i]
tabulate(nodes::AugNodes) = TabulatedNodes(nodes.x, map(i -> node_density(nodes, i), eachindex(nodes.x)))
tabulate(nodes::TabulatedNodes) = nodes

# The weighted sum of the integrand at the nodes, without an array of its values (#74).
function trapezoid_sum(nodes, weights, centre, option)
    baseline = payout_f(centre, option)
    return sum(eachindex(nodes.x, weights)) do i
        density_val, log_dens = node_density(nodes, i)
        weights[i] * innermost_value(density_val) * integrand_lrm_base(nodes.x[i], log_dens, option, baseline)
    end
end
trapezoid_sum(nodes, weights, centre, smile::FinancialMonteCarlo.AbstractSmile) = (tabulated = tabulate(nodes); map_strikes(strike -> trapezoid_sum(tabulated, weights, centre, strike), smile))

# The inner integrals of the paths S_end: one lrm_interface_aug! per path on the host, a vector (of vectors for a smile).
# map for an option: Julia 1.10 gives up on the inference of a broadcast around the broadcasts of a path, unless they were
# inferred before (#97). A broadcast for a smile: map over its paths (a vector per path) is inferred as an abstract Vector (#81).
aug_paths(law, option, vb_mc, S_end, mcBaseData) = aug_host_paths(law, option, vb_mc, S_end)
aug_host_paths(law, option, vb_mc, S_end) = map(St -> lrm_interface_aug!(law, option, vb_mc, St), S_end)
aug_host_paths(law, option::FinancialMonteCarlo.AbstractSmile, vb_mc, S_end) = lrm_interface_aug!.(Ref(law), Ref(option), Ref(vb_mc), S_end)

# On the GPU the density and the paths are on the device: the same trapezoid on a matrix of paths × nodes, evaluated with
# FinancialFFT.density_values (broadcasts and gathers) and reduced along the nodes, as lrm_paths does for the Gaussian
# laws. A smile gives one column per option. density_values builds about ten arrays of the size of the matrix, so the
# paths go in blocks of AUG_BLOCK_NODES nodes (32 MB per array with hyper duals), which keeps the memory bounded.
const AUG_BLOCK_NODES = 2^20
# One point (PureLRM, #84): the scalar S0, on the host or broadcast against the row of nodes on the device.
aug_point(law, option, vb_mc, St::Number, mcBaseData) = lrm_interface_aug!(law, option, vb_mc, St)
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
# The integrand of lrm_interface_aug! at one node: the density floored at eps, the baseline at the centre.
function aug_integrand(x, centre, dens, density_eps, option)
    density_val = floor_density(dens, density_eps)
    return innermost_value(density_val) * integrand_lrm_base(x, log(density_val), option, payout_f(centre, option))
end
