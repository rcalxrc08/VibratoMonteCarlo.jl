@isdefined(TEST_UTILS_LOADED) || include("utils.jl")
using Enzyme: EnzymeRules
using Mooncake: Mooncake

# The constants for differentiation (#128): the list of src/constants.jl against the @non_differentiable marks and the rules
# of the extensions. Internals on purpose: a constant missing in a back-end costs time, or gives a wrong derivative, without
# an error.
@testset "Constants for differentiation" begin
    VMC = VibratoMonteCarlo
    constants = VMC.CONSTANTS
    @test allunique(constants)
    @testset "exceptions of $name" for (name, exceptions) in ("ChainRules" => VMC.NOT_CHAINRULES, "Enzyme" => VMC.NOT_ENZYME, "Mooncake" => VMC.NOT_MOONCAKE)
        @test allunique(exceptions) && issubset(exceptions, constants)
    end
    # The function of a rule, from the type at the given position of its signature.
    rule_function(method, position) = Base.unwrap_unionall(method.sig).parameters[position].instance
    # @non_differentiable defines an frule, which the package writes for no other function.
    marked = [rule_function(m, 3) for m in methods(VMC.ChainRulesCore.frule) if m.module === VMC]
    @test Set(marked) == Set(setdiff(constants, VMC.NOT_CHAINRULES))
    enzyme_extension = Base.get_extension(VMC, :VibratoMonteCarloEnzymeCoreExt)
    inactive = [rule_function(m, 2) for m in methods(EnzymeRules.inactive) if m.module === enzyme_extension]
    @test Set(inactive) == Set(setdiff(constants, VMC.NOT_ENZYME))
    # Enzyme asks whether a rule applies to the arguments and never calls it: called here, for any number and type of them.
    @test all(f -> isnothing(EnzymeRules.inactive(f)) && isnothing(EnzymeRules.inactive(f, 1.0, [1.0], "")), setdiff(constants, VMC.NOT_ENZYME))
    is_primitive(f, mode, arguments...) = Mooncake.is_primitive(Mooncake.MinimalCtx, mode, Tuple{typeof(f), arguments...}, Base.get_world_counter())
    @testset "Mooncake, $mode" for mode in (Mooncake.ForwardMode, Mooncake.ReverseMode)
        @test Set(filter(f -> is_primitive(f, mode, Float64), constants)) == Set(setdiff(constants, VMC.NOT_MOONCAKE))
        # left out of the loop because its rule is written by hand
        @test is_primitive(VMC.init_lrm_vec, mode, VibratoMonteCarloStandard, MonteCarloConfiguration, Vector{Float64})
    end
end
