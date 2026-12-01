module VibratoMonteCarloForwardDiffExt
using VibratoMonteCarlo, ForwardDiff
import VibratoMonteCarlo: v_value, v_mod

# Recursive, so that nested duals (e.g. ForwardDiff.hessian) lose every derivative level.
v_value(x::ForwardDiff.Dual{Tg, T, N}) where {Tg, T <: Real, N} = v_value(ForwardDiff.value(x))

# exp(x - v_value(x)) in closed form for a first order dual: exp(0 + ε p) = 1 + ε p, the same bits as the exp (exp(0) = 1,
# p * 1 = p) without computing it at every node. Nested duals (hessians) keep the generic v_mod, as nested hyper duals.
v_mod(x::ForwardDiff.Dual{Tg, T}) where {Tg, T <: AbstractFloat} = ForwardDiff.Dual{Tg}(one(T), ForwardDiff.partials(x))
# Nested duals: the closed form of the inner level, then ForwardDiff's exp rule for the outer one (value w, partials
# w * partials), which is what exp gives at the outer level: the same bits, no exp at any level.
function v_mod(x::ForwardDiff.Dual{Tg, V}) where {Tg, V <: ForwardDiff.Dual}
    w = v_mod(ForwardDiff.value(x))
    return ForwardDiff.Dual{Tg}(w, w * ForwardDiff.partials(x))
end

end # module
