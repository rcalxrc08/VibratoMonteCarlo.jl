module VibratoMonteCarloEnzymeCoreExt
# Enzyme differentiates the floats themselves (#97), as Mooncake does: under it v_mod needs its exp form and the weight on
# the law of the subordinator is always computed. Not by rules of v_mod and carries_derivatives: on floats both are
# constants, which inference folds before Enzyme looks for a rule, so the score terms were dropped without an error.
# within_autodiff is a constant too, true only in the code that Enzyme compiles.
using VibratoMonteCarlo
using EnzymeCore: EnzymeRules, within_autodiff

VibratoMonteCarlo.differentiates_floats(::Nothing) = within_autodiff()

# The draws, made from values: the samples of the inner integration and of the subordinator
EnzymeRules.inactive(::typeof(VibratoMonteCarlo.inner_samples!), args...) = nothing
EnzymeRules.inactive(::typeof(VibratoMonteCarlo.stratified_samples!), args...) = nothing
EnzymeRules.inactive(::typeof(VibratoMonteCarlo.strata_survival), args...) = nothing
EnzymeRules.inactive(::typeof(VibratoMonteCarlo.init_lrm_vec), args...) = nothing
EnzymeRules.inactive(::typeof(VibratoMonteCarlo.draw_subordinator), args...) = nothing
# the payoffs at the nodes of the FFT density, values only
EnzymeRules.inactive(::typeof(VibratoMonteCarlo.node_payoffs), args...) = nothing
# the exercise regions are found on values
EnzymeRules.inactive(::typeof(VibratoMonteCarlo.exercise_regions), args...) = nothing

end # module
