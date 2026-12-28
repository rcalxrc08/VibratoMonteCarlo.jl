module VibratoMonteCarlo
# AD backends are supported through package extensions, see ext/. The stages, in order (contracts in src/0N_*/CONTEXT.md):
# methods and inner integrations, outer simulation, inner integration of the last step, European pricers, American pricers.
using FinancialMonteCarlo, Statistics, MuladdMacro, IrrationalConstants, PatternVectors
using FastGaussQuadrature: gausshermite, gausslegendre
# the value of a number without its derivatives, every AD number type and the floats that Enzyme and Mooncake differentiate,
# with a zero derivative (FinancialToolbox#81, #120)
using FinancialToolbox.PrimalValues: innermost_value
# exp without a branch, so that the loops over the paths vectorize (FinancialToolbox#94)
using FinancialToolbox: BranchFreeMath
include("01_methods/utils.jl")
include("01_methods/stratification.jl")
include("01_methods/methods.jl")
include("02_simulation/simulate_with_jump_times.jl")
include("02_simulation/simulate_with_last_vol.jl")
include("02_simulation/subordinator.jl")
include("03_inner_integration/path_blocks.jl")
include("03_inner_integration/lrm.jl")
include("03_inner_integration/lrm_aug.jl")
include("03_inner_integration/chain_rules.jl")
include("04_european/vibrato.jl")
include("04_european/pure_lrm.jl")
include("04_european/vibrato_saltando.jl")
include("04_european/error_estimates.jl")
include("05_american/vibrato_am.jl")
# last: it names functions of every stage
include("constants.jl")

export pricer, Vibrato, VibratoSaltando, PureLRM, VibratoMonteCarloAnalytic, VibratoMonteCarloStandard, VibratoMonteCarloGaussLegendre

end # module
