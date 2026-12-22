module VibratoMonteCarloMooncakeExt
using VibratoMonteCarlo, Mooncake
using VibratoMonteCarlo: detached_value, draw_subordinator, exercise_regions, init_lrm_vec, set_seed!
using Mooncake: @is_primitive, @mooncake_overlay, @zero_derivative, CoDual, Dual, MinimalCtx, NoPullback, primal, zero_tangent

# Mooncake differentiates the floats themselves: v_mod needs the exp form, since the constant 1 of a float has no
# derivative and drops every score term, and carries_derivatives is true. The exp keeps every order right.
@mooncake_overlay VibratoMonteCarlo.differentiates_floats(::Nothing) = true
# innermost_value of a float. Not the rule of FinancialToolbox: Mooncake's own Hessians are right with it, but
# DifferentiationInterface differentiates the gradient itself, where the identity is already inlined, and the derivative
# went through: exp(x - innermost_value(x)) had a zero second derivative, without an error (#96). A call that is never
# inlined keeps its rule there too.
@zero_derivative MinimalCtx Tuple{typeof(detached_value), Base.IEEEFloat}

# The pivoted QR of the regressions of the exercise policy ends in a foreigncall, and it only sees values.
@zero_derivative MinimalCtx Tuple{typeof(exercise_regions), Vararg}

# The seeding, and the nodes and draws made from values, for the same nested derivative: it reaches the foreigncalls of the
# generator and the code of FastGaussQuadrature, which have no forward rule (#96). The rules of the
# functions that return vectors are written by hand: zero_derivative fails there on a tuple of vectors.
@zero_derivative MinimalCtx Tuple{typeof(set_seed!), Any}
zero_tangents(z::Tuple) = map(zero_tangents, z)
zero_tangents(z) = zero_tangent(z)
@is_primitive MinimalCtx Tuple{typeof(init_lrm_vec), Any, Any, Any}
function Mooncake.frule!!(::Dual{typeof(init_lrm_vec)}, x::Dual, mcBaseData::Dual, paths::Dual)
    Z = init_lrm_vec(primal(x), primal(mcBaseData), primal(paths))
    return Dual(Z, zero_tangents(Z))
end
function Mooncake.rrule!!(f::CoDual{typeof(init_lrm_vec)}, x::CoDual, mcBaseData::CoDual, paths::CoDual)
    Z = init_lrm_vec(primal(x), primal(mcBaseData), primal(paths))
    return CoDual(Z, Mooncake.fdata(zero_tangents(Z))), NoPullback(f, x, mcBaseData, paths)
end
@zero_derivative MinimalCtx Tuple{typeof(draw_subordinator), Any, Any}
# The strata of VibratoMonteCarloStratified are constants, also when the method is built in the differentiated function (#103).
@zero_derivative MinimalCtx Tuple{typeof(VibratoMonteCarlo.strata_survival), Vararg}

end # module
