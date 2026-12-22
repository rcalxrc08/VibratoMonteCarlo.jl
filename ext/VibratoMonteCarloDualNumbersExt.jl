module VibratoMonteCarloDualNumbersExt
using VibratoMonteCarlo, DualNumbers
import VibratoMonteCarlo: derivative_order, raise_order, v_mod

derivative_order(::Type{Dual{T}}) where {T} = raise_order(derivative_order(T), 1)

function v_mod(x::Dual{T}) where {T <: AbstractFloat}
    return dual(one(T), x.epsilon)
end

end # module
