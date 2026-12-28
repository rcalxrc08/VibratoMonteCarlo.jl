module VibratoMonteCarloMooncakeExt
using VibratoMonteCarlo, Mooncake
using VibratoMonteCarlo: init_lrm_vec
using Mooncake: @is_primitive, @mooncake_overlay, @zero_derivative, CoDual, Dual, MinimalCtx, NoPullback, primal, zero_tangent

# Mooncake differentiates the floats themselves: v_mod needs the exp form, since the constant 1 of a float has no
# derivative and drops every score term, and carries_derivatives is true. The exp keeps every order right.
@mooncake_overlay VibratoMonteCarlo.differentiates_floats(::Nothing) = true

# Mooncake does not read the marks of ChainRules: the constants for differentiation are zero-derivative primitives, run on
# the values instead of traced. The list, and what is left out of it here, is in src/constants.jl (#128). Among them the
# seeding, the nodes and the draws, for the gradient differentiated again: it reaches the foreigncalls of the generator, of the
# regressions of the exercise policy and of FastGaussQuadrature, which have no forward rule (#96).
for f in setdiff(VibratoMonteCarlo.CONSTANTS, VibratoMonteCarlo.NOT_MOONCAKE)
    @eval @zero_derivative MinimalCtx Tuple{$(typeof(f)), Vararg}
end

# The rule of init_lrm_vec is written by hand: zero_derivative failed there on a tuple of vectors.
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

end # module
