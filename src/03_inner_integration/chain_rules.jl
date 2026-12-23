# Zygote differentiates the floats themselves (#97), as Mooncake and Enzyme do: the rules of the functions that need more
# than the derivative of their code. It does not support mutation, so only PureLRM, which simulates no path, works with it.
using ChainRulesCore: ChainRulesCore, NoTangent, ZeroTangent, unthunk, @non_differentiable

# exp(x - innermost_value(x)), not the constant 1 of a float, which drops every score term. The derivative of v_mod is
# v_mod, called again in the pullback so that a second differentiation goes through it.
function ChainRulesCore.rrule(::typeof(v_mod), x::Real)
    v_mod_pullback(Δ) = (NoTangent(), unthunk(Δ) * v_mod(x))
    return v_mod(x), v_mod_pullback
end
# any float of the differentiated code may carry derivatives
function ChainRulesCore.rrule(::typeof(carries_derivatives), x::AbstractFloat)
    carries_derivatives_pullback(_) = (NoTangent(), ZeroTangent())
    return true, carries_derivatives_pullback
end
function ChainRulesCore.rrule(::typeof(derivative_order), x::AbstractFloat)
    derivative_order_pullback(_) = (NoTangent(), ZeroTangent())
    return nothing, derivative_order_pullback
end

# the nodes and the draws, built from values
@non_differentiable init_lrm_vec(::Any, ::Any, ::Any)
@non_differentiable inner_samples!(::Any, ::Any)
@non_differentiable stratified_samples!(::Any, ::Any)
@non_differentiable strata_survival(::Any, ::Any, ::Any)
@non_differentiable density_grid(::Any, ::Any)
@non_differentiable density_cell(::Any, ::Any)
@non_differentiable node_payoffs(::Any, ::Any, ::Any)
@non_differentiable trapezoid_weights(::Any)
@non_differentiable singular_points(::Any)
@non_differentiable grid_moments(::Any, ::Any, ::Any)
@non_differentiable set_seed!(::Any)

# the methods that simulate paths: an error at their first line instead of the one of whatever Zygote meets first
ChainRulesCore.rrule(::typeof(seed_paths!), ::Any) = throw(ArgumentError("Zygote differentiates PureLRM only: it does not support the mutation of arrays, which the methods that simulate paths need. Use ForwardDiff, ReverseDiff, Mooncake or Enzyme for them."))
