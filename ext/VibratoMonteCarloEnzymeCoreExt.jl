module VibratoMonteCarloEnzymeCoreExt
# Enzyme differentiates the floats themselves (#97), as Mooncake does: under it v_mod needs its exp form and the weight on
# the law of the subordinator is always computed. Not by rules of v_mod and carries_derivatives: on floats both are
# constants, which inference folds before Enzyme looks for a rule, so the score terms were dropped without an error.
# within_autodiff is a constant too, true only in the code that Enzyme compiles.
using VibratoMonteCarlo
using EnzymeCore: EnzymeRules, within_autodiff

VibratoMonteCarlo.differentiates_floats(::Nothing) = within_autodiff()

# Enzyme does not read the marks of ChainRules: the constants for differentiation are inactive. The list, and what is left
# out of it here, is in src/constants.jl (#128).
for f in setdiff(VibratoMonteCarlo.CONSTANTS, VibratoMonteCarlo.NOT_ENZYME)
    @eval EnzymeRules.inactive(::$(typeof(f)), args...) = nothing
end

end # module
