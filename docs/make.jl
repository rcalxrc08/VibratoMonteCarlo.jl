using Documenter, DocumenterCitations, VibratoMonteCarlo, FinancialMonteCarlo
# Documenter takes the logo and the favicon from the assets: etc/ holds the only copies, and git keeps no empty folder.
assets = mkpath(joinpath(@__DIR__, "src", "assets"))
for asset in ("logo.png", "favicon.ico")
    cp(joinpath(@__DIR__, "..", "etc", asset), joinpath(assets, asset), force = true)
end
# The figures are computed with the package, in a light and a dark variant (see figures.jl and assets/figures.css), and
# the derived formulas are generated with Symbolics (formulas.jl, called by the @eval blocks of the pages): each in a
# module of its own, so that Plots and Symbolics do not clash with the names of the packages in Main.
module DocumentationFigures
include(joinpath(@__DIR__, "figures.jl"))
end
module DocumentationFormulas
include(joinpath(@__DIR__, "formulas.jl"))
end
bib = CitationBibliography(joinpath(@__DIR__, "src", "refs.bib"); style = :authoryear)
makedocs(format = Documenter.HTML(prettyurls = get(ENV, "CI", nothing) == "true", canonical = "https://rcalxrc08.github.io/VibratoMonteCarlo.jl/", assets = ["assets/favicon.ico", "assets/figures.css", "assets/style.css", "assets/site.css", "assets/home.css", "assets/citations.css", "assets/theme.js", "assets/page.js"], edit_link = "master", size_threshold = 400 * 2^10), repo = Remotes.GitHub("rcalxrc08", "VibratoMonteCarlo.jl"), sitename = "VibratoMonteCarlo.jl", modules = [VibratoMonteCarlo], checkdocs = :exports, plugins = [bib], pages = [
    "Home" => "index.md",
    "Tutorial" => "tutorial.md",
    "Guides" => ["Choose a method" => "methods.md", "Smiles, errors and American options" => "usage.md", "Choose a differentiation package" => "ad.md", "Use a GPU" => "gpu.md"],
    "Explanation" => ["Pathwise and likelihood ratio methods" => "lrm.md", "Vibrato and Vibrato Saltando" => "vibrato.md", "The Spectral Theorem" => "spectral.md", "Numerical refinements" => "refinements.md", "American options" => "american.md"],
    "Reference" => ["API" => "api.md", "References" => "references.md"],
])
