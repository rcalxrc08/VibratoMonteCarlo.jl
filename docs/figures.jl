# Figures of the documentation, computed with the package at build time and saved as SVG in src/assets/figures, in a
# light and a dark variant: the stylesheet assets/figures.css shows the one of the theme of the reader.
using VibratoMonteCarlo, FinancialMonteCarlo, FinancialFFT, FinancialToolbox, ForwardDiff, HyperDualNumbers, Plots, Printf
# GR draws without a display on the CI runner
ENV["GKSwstype"] = get(ENV, "GKSwstype", "100")
gr()

const FIGURES = mkpath(joinpath(@__DIR__, "src", "assets", "figures"))

# The palette of the figures, in the order of its use: blue, teal, amber; `quiet` for the marks that are context. The diverging
# pair is blue below zero and amber above. The light variants are darker steps of the same hues.
const THEMES = (light = (series = ["#2563d9", "#0a8a6f", "#b86e0b"], quiet = "#a7adb8", ring = "#ffffff", text = "#1f2328", muted = "#5b6470", axis = "#b9b4ab", grid = "#e6e3de", floor = "#f3f1ec", mesh = ["#dfe5f0", "#8fa9d6"], diverging = ["#2563d9", "#f1efeb", "#c47a12"], ramp = ["#9db8ec", "#2563d9", "#12306b"]), dark = (series = ["#4f8cff", "#00d4aa", "#ffb84d"], quiet = "#5a6684", ring = "#0b1020", text = "#f5f7fa", muted = "#a0aec0", axis = "#3a4466", grid = "#252d47", floor = "#151b2e", mesh = ["#1b2442", "#3d5596"], diverging = ["#4f8cff", "#1d2540", "#ffb84d"], ramp = ["#c3d6ff", "#4f8cff", "#2b4a8c"]))
# The second encoding of the series, for a reader who does not see the colours
const MARKERS = [:circle, :rect, :utriangle]

# 760 points wide, the column of the text: on a phone a figure scrolls inside its frame instead of getting too small to read (site.css)
function base_plot(theme; kwargs...)
    return plot(; size = (760, 430), background_color = :transparent, foreground_color_text = theme.muted, foreground_color_guide = theme.muted, foreground_color_axis = theme.axis, foreground_color_border = theme.axis, foreground_color_legend = nothing, legend_background_color = :transparent, legendfontcolor = theme.text, titlefontcolor = theme.text, gridcolor = theme.grid, gridalpha = 1, gridlinewidth = 1, framestyle = :axes, fontfamily = "sans-serif", titlefontsize = 11, guidefontsize = 10, tickfontsize = 9, legendfontsize = 10, titlelocation = :left, left_margin = 3Plots.mm, bottom_margin = 3Plots.mm, kwargs...)
end

function save_themes(draw, name)
    for (theme_name, theme) in pairs(THEMES)
        savefig(draw(theme), joinpath(FIGURES, "$name-$theme_name.svg"))
    end
end

# The @example blocks of a page, run in a module of their own up to the one that defines `last_name`, so that a figure
# shows the data of the page without a copy of its code. The bindings are newer than this function: they are read in
# the latest world.
function page_module(page_name, block_name, last_name)
    page = read(joinpath(@__DIR__, "src", page_name), String)
    # not the name of the block alone: a page may give it to a variable, and a module has its own name as a constant
    example = Module(Symbol(block_name, :_page))
    for block in eachmatch(Regex("```@example $block_name\\r?\\n(.*?)```", "s"), page)
        Base.include_string(example, block.captures[1])
        Base.invokelatest(isdefined, example, last_name) && break
    end
    return example
end
"The variables `names` of a page, as a named tuple."
from_page(page, names...) = Base.invokelatest(() -> NamedTuple{names}(map(name -> getfield(page, name), names)))

# The picture of the home page, an SVG written by hand from the variables of the @example block of index.md: the gamma of a binary call
# by Vibrato and by plain simulations, on the same paths, and the exact one.
function hero_svg(theme, (; spots, gammas, usual_gammas))
    W, H, left, right, top, bottom = 960, 720, 96, 930, 50, 640
    exact(S) = blsbin(Hyper(S, 1.0, 1.0, 0.0), 100.0, 0.02, 1.0, 0.2, 0.01).epsilon12
    largest = 1.05 * maximum(abs, usual_gammas)
    X(S) = muladd(right - left, (S - 70) / 60, left)
    Y(g) = muladd(bottom - top, (largest - g) / (2 * largest), top)
    below, _, above = theme.diverging
    label(x, y, s; anchor = "middle") = @sprintf("<text x=\"%.1f\" y=\"%.1f\" fill=\"%s\" font-size=\"21\" text-anchor=\"%s\">%s</text>", x, y, theme.muted, anchor, s)
    io = IOBuffer()
    print(io, """<svg xmlns="http://www.w3.org/2000/svg" width="$W" height="$H" viewBox="0 0 $W $H" font-family="system-ui, -apple-system, Segoe UI, Roboto, sans-serif">""")
    unit = largest > 0.01 ? 0.01 : largest > 0.004 ? 0.004 : 0.002
    for g = -unit:unit:unit
        print(io, "<line x1=\"$left\" y1=\"$(Y(g))\" x2=\"$right\" y2=\"$(Y(g))\" stroke=\"$(g == 0 ? theme.axis : theme.grid)\"/>", label(left - 12, Y(g) + 7, g == 0 ? "0" : replace(string(g), "-" => "−"); anchor = "end"))
    end
    foreach(S -> print(io, label(X(S), bottom + 36, string(S))), 70:10:130)
    print(io, label((left + right) / 2, bottom + 70, "spot"), label(left - 70, top - 20, "gamma"; anchor = "start"))
    for (S, g) in zip(spots, usual_gammas)
        print(io, @sprintf("<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" stroke=\"%s\" stroke-width=\"1.5\" stroke-opacity=\"0.45\"/><circle cx=\"%.1f\" cy=\"%.1f\" r=\"8\" fill=\"%s\" stroke=\"%s\" stroke-width=\"1.6\"/>", X(S), Y(exact(S)), X(S), Y(g), above, X(S), Y(g), above, theme.ring))
    end
    points = join((@sprintf("%.1f,%.1f", X(S), Y(exact(S))) for S = 70.0:0.5:130.0), " ")
    print(io, "<polyline points=\"$points\" fill=\"none\" stroke=\"$(theme.text)\" stroke-width=\"2.5\"/>")
    for (S, g) in zip(spots, gammas)
        print(io, @sprintf("<circle cx=\"%.1f\" cy=\"%.1f\" r=\"8\" fill=\"%s\" stroke=\"%s\" stroke-width=\"1.6\"/>", X(S), Y(g), below, theme.ring))
    end
    print(io, "</svg>")
    return String(take!(io))
end
let page = from_page(page_module("index.md", "home", :gammas), :spots, :gammas, :usual_gammas)
    for (name, theme) in pairs(THEMES)
        write(joinpath(FIGURES, "hero-$name.svg"), hero_svg(theme, page))
    end
end

const r, d, T, K, σ = 0.02, 0.0, 1.0, 100.0, 0.2
const zero_rate = ZeroRate(r)
value_delta_gamma(x::Hyper) = (x.value, x.epsilon1, x.epsilon12)
hyper_of(x) = Hyper(x, 1.0, 1.0, 0.0)

# Delta and gamma of a binary call, the payoff with a jump at the strike: plain Monte Carlo has zero pathwise derivative,
# Vibrato gets them from hyper dual numbers, on 10^4 paths, against the formula of Black and Scholes.
function binary_greeks_figure(theme)
    spots = collect(range(70.0, 130.0, length = 25))
    fine = range(70.0, 130.0, length = 301)
    mc = MonteCarloConfiguration(10_000, 10; sampling = AntitheticMC())
    option = BinaryEuropeanOption(T, K)
    exact(S0) = value_delta_gamma(blsbin(hyper_of(S0), K, r, T, σ, d))
    vibrato(S0) = value_delta_gamma(pricer(BlackScholesProcess(σ), Underlying(hyper_of(S0), d), zero_rate, Vibrato(mc, VibratoMonteCarloGaussLegendre()), option))
    estimates = vibrato.(spots)
    panels = map(((2, "delta"), (3, "gamma"))) do (k, name)
        p = base_plot(theme; title = "$(uppercasefirst(name)): Vibrato (dots) and the formula (line)", xlabel = "spot", ylabel = name, legend = false)
        plot!(p, fine, [exact(S0)[k] for S0 in fine]; label = "formula", color = theme.muted, linewidth = 1.5, linestyle = :dash)
        scatter!(p, spots, [e[k] for e in estimates]; label = "Vibrato, 10,000 paths", color = theme.series[1], marker = MARKERS[1], markersize = 5, markerstrokecolor = theme.ring, markerstrokewidth = 1)
        return p
    end
    return plot(panels...; layout = (1, 2), size = (820, 340))
end

# The inner integration alone: PureLRM on Black and Scholes is one integral against the density at maturity, so its error
# is the error of the quadrature, here on the gamma of a binary call, whose payoff jumps at the strike.
function quadrature_figure(theme)
    option = BinaryEuropeanOption(T, K)
    model = BlackScholesProcess(σ)
    mc = MonteCarloConfiguration(1, 1)
    exact = value_delta_gamma(blsbin(hyper_of(K), K, r, T, σ, d))[3]
    floor_error = 1e-16
    error(vb) = max(abs(value_delta_gamma(pricer(model, Underlying(hyper_of(K), d), zero_rate, PureLRM(mc, vb), option))[3] - exact) / abs(exact), floor_error)
    families = ["Gauss–Legendre, split at the strike" => [(2n, VibratoMonteCarloGaussLegendre(n)) for n in [2, 4, 6, 8, 12, 16, 24, 32, 48]], "equal steps" => [(n, VibratoMonteCarloAnalytic(n)) for n in [8, 16, 32, 64, 128, 256, 512, 1024]], "random points" => [(n, VibratoMonteCarloStandard(n)) for n in [8, 32, 128, 512, 2048, 8192]]]
    p = base_plot(theme; title = "Error of the gamma of a binary call", xlabel = "points of the integral", ylabel = "relative error", xscale = :log10, yscale = :log10, legend = :bottomright, size = (820, 430), ylims = (1e-16, 10), yticks = 10.0 .^ (-16:2:0))
    for (j, (name, family)) in enumerate(families)
        plot!(p, first.(family), [error(vb) for (_, vb) in family]; label = name, color = theme.series[j], linewidth = 2, marker = MARKERS[j], markersize = 5, markerstrokecolor = theme.ring, markerstrokewidth = 1)
    end
    return p
end

# Variance Gamma: the FFT density of the last step is singular when dt / κ is small, while VibratoSaltando conditions on
# the subordinator and does not depend on the time grid. Error of the gamma of a call against the Lewis formula.
function variance_gamma_figure(theme)
    κ = 0.2
    model = VarianceGammaProcess(0.2, -0.15, κ)
    option = EuropeanOption(T, K)
    exact = value_delta_gamma(pricer(model, Underlying(hyper_of(100.0), d), zero_rate, LewisMethod(400.0, 200_000), option))[3]
    steps = [2, 4, 8, 16, 32]
    mc(n) = MonteCarloConfiguration(20_000, n; sampling = AntitheticMC())
    rel(x) = abs(value_delta_gamma(x)[3] - exact) / abs(exact)
    fft = [rel(pricer(model, Underlying(hyper_of(100.0), d), zero_rate, Vibrato(mc(n), VibratoMonteCarloAnalytic()), option)) for n in steps]
    saltando = [rel(pricer(model, Underlying(hyper_of(100.0), d), zero_rate, VibratoSaltando(mc(n), VibratoMonteCarloGaussLegendre()), option)) for n in steps]
    ratio = (T ./ steps) ./ κ
    p = base_plot(theme; title = "Error of the gamma of a Variance Gamma call, 20,000 paths", xlabel = "length of the last step, divided by κ", ylabel = "relative error", xscale = :log10, yscale = :log10, legend = :topleft, size = (820, 430), xflip = true, xticks = (ratio, string.(round.(ratio, sigdigits = 3))), ylims = (1e-4, 1e5), yticks = 10.0 .^ (-4:2:4))
    plot!(p, ratio, fft; label = "Vibrato", color = theme.series[1], linewidth = 2, marker = MARKERS[1], markersize = 5, markerstrokecolor = theme.ring, markerstrokewidth = 1)
    plot!(p, ratio, saltando; label = "Vibrato Saltando", color = theme.series[2], linewidth = 2, marker = MARKERS[2], markersize = 5, markerstrokecolor = theme.ring, markerstrokewidth = 1)
    return p
end

save_themes(binary_greeks_figure, "binary_greeks")
save_themes(quadrature_figure, "quadrature")
save_themes(variance_gamma_figure, "variance_gamma")
