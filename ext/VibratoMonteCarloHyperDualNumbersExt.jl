module VibratoMonteCarloHyperDualNumbersExt
using VibratoMonteCarlo, HyperDualNumbers, MuladdMacro
import VibratoMonteCarlo: derivative_order, raise_order, v_mod

derivative_order(::Type{Hyper{T}}) where {T} = raise_order(derivative_order(T), 2)

function v_mod(x::Hyper{T}) where {T <: AbstractFloat}
    der_2 = @muladd x.epsilon12 + x.epsilon1 * x.epsilon2
    return hyper(one(T), x.epsilon1, x.epsilon2, der_2)
end

end # module
