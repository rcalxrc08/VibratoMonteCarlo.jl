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
    x = range(f.a, step = f.dx, length = length(f.values))
    w = v_value.(f.values) .* f.dx
    m = sum(x .* w)
    s = sqrt(sum(@. (x - m)^2 * w))
    return FFTStepLaw(f, m, s)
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
value_law(f::FinancialFFT.FFTDensity) = fft_step_law(FinancialFFT.FFTDensity(v_value.(f.values), f.a, f.b, f.dx))

# The inner integral of one path. As for Gaussian processes, x_min and x_max are in standard deviations of the log
# increment around its mean, and the grid is built from values only, so it carries no derivative.
function lrm_interface_aug!(law::FFTStepLaw, eu_opt, mc::VibratoMonteCarloAnalytic, St)
    z = analytic_grid(mc, St)
    centre = v_value(log(St)) + law.mean
    # a vector, not a range: shifting a range by an AD number makes a range of AD numbers, which TaylorSeries cannot index
    x = collect(centre .+ law.std .* z)
    # FinancialFFT.density_values is vectorized: all the nodes in one call, shifted by log(St) itself, which carries the
    # pathwise derivatives. The density is zero outside its range: the floor keeps the logarithm finite there.
    dens = FinancialFFT.density_values(law.density, x .- log(St))
    density_val = floor_density.(dens, eps_value(first(dens)))
    log_density = log.(density_val)
    # trapezoid: weights 1, 2, ..., 2, 1 times dx / 2
    return law.std * step(z) * trapezoid_sum(x, density_val, log_density, trapezoid_weights(mc.Npoints), centre, eu_opt) / 2
end

# The weighted sum of the integrand at the nodes, without an array of its values; a smile shares the density of the path
# and is summed strike by strike (#74).
function trapezoid_sum(x, density_val, log_density, weights, centre, option)
    baseline = payout_f(centre, option)
    return sum(i -> weights[i] * v_value(density_val[i]) * integrand_lrm_base(x[i], log_density[i], option, baseline), eachindex(x, density_val, log_density))
end
trapezoid_sum(x, density_val, log_density, weights, centre, smile::FinancialMonteCarlo.AbstractSmile) = map_strikes(strike -> trapezoid_sum(x, density_val, log_density, weights, centre, strike), smile)

# The inner integrals of the paths S_end: one lrm_interface_aug! per path on the host, a vector (of vectors for a smile).
aug_paths(law, option, vb_mc, S_end, mcBaseData) = map(St -> lrm_interface_aug!(law, option, vb_mc, St), S_end)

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
    return reduce(vcat, [aug_block(law, option, z_row, w_row, view(S_end, paths)) for paths in Iterators.partition(eachindex(S_end), block)])
end
function aug_block(law::FFTStepLaw, option, z_row, w_row, St)
    log_St = log.(St)
    centre = @. v_value(log_St) + law.mean
    x = @muladd @. centre + law.std * z_row
    dens = FinancialFFT.density_values(law.density, x .- log_St)
    return aug_columns(x, centre, dens, w_row, option)
end
aug_columns(x, centre, dens, w_row, option) = (density_eps = eps_value(zero(eltype(dens))); sum_nodes(@. aug_integrand(x, centre, dens, density_eps, option) * w_row))
aug_columns(x, centre, dens, w_row, smile::FinancialMonteCarlo.AbstractSmile) = reduce(hcat, map_strikes(strike -> aug_columns(x, centre, dens, w_row, strike), smile))
# The density floored at eps (a float), in the type of the density: max(::Hyper, ::Float64) returns either argument
# unconverted, so it is not inferred (#52), and a broadcast on the GPU needs a concrete type.
floor_density(dens, density_eps) = ifelse(v_value(dens) < density_eps, zero(dens) + density_eps, dens)
# The integrand of lrm_interface_aug! at one node: the density floored at eps, the baseline at the centre.
function aug_integrand(x, centre, dens, density_eps, option)
    density_val = floor_density(dens, density_eps)
    return v_value(density_val) * integrand_lrm_base(x, log(density_val), option, payout_f(centre, option))
end
