include("utils.jl")

const TEST_FILES = [
    "context", "backends", "vibrato_models", "forwarddiff", "taylor", "regressions", "levy", "american", "conditional",
    "gauss_legendre", "path_blocks", "stratified", "smiles", "plans", "error_estimates", "constants", "mooncake",
    "enzyme", "zygote", "hessians", "examples", "quality", "rate_curves"
]
# The files can be selected: Pkg.test(test_args = ["levy", "plans"]) runs levy.jl and plans.jl, Pkg.test() all of them.
for name in ARGS
    name in TEST_FILES || error("no test file named $name")
end

@testset "VibratoMonteCarlo" begin
    for name in (isempty(ARGS) ? TEST_FILES : ARGS)
        # the testsets report only at the end: a hung file shows up by name in the log, and the times share the files among the jobs of CI
        @info "Running $name.jl"
        flush(stderr)
        elapsed = @elapsed include("$name.jl")
        @info "Finished $name.jl in $(round(elapsed, digits = 1)) s"
        flush(stderr)
    end
    # Accuracy checks against Lewis (a mean over 16 seeds for VibratoSaltando, #34), slow, run with VIBRATO_TEST_ACCURACY=true.
    if get(ENV, "VIBRATO_TEST_ACCURACY", "false") == "true"
        include("check/accuracy.jl")
    end
end
