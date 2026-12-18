module VibratoMonteCarloMooncakeExt
using VibratoMonteCarlo, Mooncake
import VibratoMonteCarlo: v_mod
using VibratoMonteCarlo: innermost_value
using Mooncake: @mooncake_overlay, @zero_derivative, MinimalCtx

# Mooncake differentiates the floats themselves: innermost_value stops the gradient (its rule is in FinancialToolbox),
# and v_mod needs the derivatives of exp(d) at d = x - innermost_value(x) = 0, since v_mod(::AbstractFloat) = 1 has none
# and drops every score term. Its Taylor polynomial 1 + d + d^2 / 2 gives them without the exp: exactly 1, with first
# and second derivatives 1, so gradients and Hessians (Mooncake over Mooncake) match the exp form; only a third
# derivative would differ.
@mooncake_overlay function v_mod(x::Base.IEEEFloat)
    d = x - innermost_value(x)
    return muladd(d, muladd(d, oftype(d, 0.5), one(d)), one(d))
end
@mooncake_overlay VibratoMonteCarlo.carries_derivatives(::Base.IEEEFloat) = true

# The pivoted QR of the regressions of the exercise policy ends in a foreigncall, and it only sees values.
@zero_derivative MinimalCtx Tuple{typeof(VibratoMonteCarlo.exercise_regions), Vararg}

end # module
