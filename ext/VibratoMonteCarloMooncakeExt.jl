module VibratoMonteCarloMooncakeExt
using VibratoMonteCarlo, Mooncake
import VibratoMonteCarlo: v_mod
using VibratoMonteCarlo: innermost_value
using Mooncake: @mooncake_overlay, @zero_derivative, MinimalCtx

# Mooncake differentiates the floats themselves: innermost_value stops the gradient (its rule is in FinancialToolbox),
# and v_mod needs the exp form, since v_mod(::AbstractFloat) = 1 has no derivative and drops every score term. The exp
# keeps every order right (Hessians included).
@mooncake_overlay v_mod(x::Base.IEEEFloat) = exp(x - innermost_value(x))
@mooncake_overlay VibratoMonteCarlo.carries_derivatives(::Base.IEEEFloat) = true

# The pivoted QR of the regressions of the exercise policy ends in a foreigncall, and it only sees values.
@zero_derivative MinimalCtx Tuple{typeof(VibratoMonteCarlo.exercise_regions), Vararg}
# The strata of VibratoMonteCarloStratified are constants, also when the method is built in the differentiated function (#103).
@zero_derivative MinimalCtx Tuple{typeof(VibratoMonteCarlo.strata_survival), Vararg}

end # module
