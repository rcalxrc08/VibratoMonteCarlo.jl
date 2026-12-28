include("utils.jl")

@testset "VibratoMonteCarlo" begin
    include("context.jl")
    include("backends.jl")
    include("vibrato_models.jl")
    include("forwarddiff.jl")
    include("taylor.jl")
    include("regressions.jl")
    include("levy.jl")
    include("american.jl")
    include("conditional.jl")
    include("gauss_legendre.jl")
    include("path_blocks.jl")
    include("stratified.jl")
    include("smiles.jl")
    include("plans.jl")
    include("error_estimates.jl")
    include("constants.jl")
    include("mooncake.jl")
    include("enzyme.jl")
    include("zygote.jl")
    include("hessians.jl")
    include("examples.jl")
    include("quality.jl")
    include("rate_curves.jl")
    # Accuracy checks against Lewis (a mean over 16 seeds for VibratoSaltando, #34), slow, run with VIBRATO_TEST_ACCURACY=true.
    if get(ENV, "VIBRATO_TEST_ACCURACY", "false") == "true"
        include("check/accuracy.jl")
    end
end
