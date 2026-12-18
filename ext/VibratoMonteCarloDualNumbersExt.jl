module VibratoMonteCarloDualNumbersExt
using VibratoMonteCarlo, DualNumbers
import VibratoMonteCarlo: v_mod

function v_mod(x::Dual{T}) where {T <: AbstractFloat}
    return dual(one(T), x.epsilon)
end

end # module
