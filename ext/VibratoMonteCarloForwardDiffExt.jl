module VibratoMonteCarloForwardDiffExt
using VibratoMonteCarlo, ForwardDiff
import VibratoMonteCarlo: derivative_order, raise_order, v_mod

# one order per level of nesting
derivative_order(::Type{ForwardDiff.Dual{Tg, V, N}}) where {Tg, V, N} = raise_order(derivative_order(V), 1)

# First order: the value itself, and exp(x - innermost_value(x)) in closed form, exp(0 + ε p) = 1 + ε p: the same bits as the exp
# (exp(0) = 1, p * 1 = p) without computing it at every node (0.78-0.97 of the time of a gradient).
v_mod(x::ForwardDiff.Dual{Tg, V}) where {Tg, V <: AbstractFloat} = ForwardDiff.Dual{Tg}(one(V), ForwardDiff.partials(x))
# Nested (e.g. ForwardDiff.hessian): every derivative level stripped; v_mod is the closed form w of the inner level, then
# ForwardDiff's exp rule for the outer one (value w, partials w * partials): the same bits as the exp, no exp at any level.
function v_mod(x::ForwardDiff.Dual{Tg}) where {Tg}
    w = v_mod(ForwardDiff.value(x))
    return ForwardDiff.Dual{Tg}(w, w * ForwardDiff.partials(x))
end

end # module
