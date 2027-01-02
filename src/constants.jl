# The constants for differentiation (#128): one list for the three rule systems, which do not read each other's marks.
# Included last, since it names functions of every stage. ChainRules (Zygote) reads the @non_differentiable marks of
# 03_inner_integration/chain_rules.jl; the extensions of Enzyme and Mooncake define their rules in a loop over this list.
# What a back-end leaves out is below, with the reason. test/constants.jl compares the list with the marks and with the rules.
#
# A function of the list has no derivative with respect to any argument, for any number type: it takes checks, types, sizes,
# nodes and draws, or it strips its arguments with innermost_value. Never a function that asks differentiates_floats
# (derivative_order, moment_count, carries_derivatives, v_mod): the body of a constant runs as a plain call, where the answer
# is false and the score terms are dropped without an error.
const CONSTANTS = (
    # the checks
    check_argument,
    check_domain,
    check_positive,
    check_grid,
    check_strata,
    check_mode,
    check_inner,
    check_fft_rule,
    # types, sizes and flags
    rng_type,
    eps_value,
    shift_powers,
    # the nodes and weights of the inner rules, and where they are split
    trapezoid_weights,
    analytic_grid,
    init_lrm_vec,
    strata_survival,
    singular_points,
    # the moments of the payoff at the nodes, and of the bridge between two exercise dates
    moment_table,
    bridge_table,
    # the seeding and the draws; the samples of a path are written in the buffers that init_lrm_vec made
    set_seed!,
    inner_samples!,
    stratified_samples!,
    draw_subordinator,
    # the payoffs, taken at values
    payout_s,
    payout_f,
    node_payoffs,
    # the FFT density on values: its moments, the nodes and their cells
    grid_moments,
    density_grid,
    density_cell,
    value_law,
    # the exercise policy of the American options, frozen, with the simulation of its paths on Black-Scholes
    exercise_regions,
    exercise_dates
)

# Not marked @non_differentiable: only the methods that simulate paths call them, and Zygote stops at their first line
# (seed_paths!).
const NOT_CHAINRULES = (draw_subordinator, moment_table, bridge_table, value_law, exercise_regions, exercise_dates)
# Not inactive for Enzyme. The payoffs are called at every node, where a rule is a call that is not inlined: the gradients of
# the Gaussian rules took 1.1 to 1.2 times as long. The arrays of the other two are stored next to active ones, and a
# constant array there needs runtime activity, which the pricers through the FFT density do not need otherwise.
const NOT_ENZYME = (payout_s, payout_f, density_grid, value_law)
# Not in the loop of Mooncake. init_lrm_vec has a rule written by hand in the extension, because zero_derivative failed on a
# tuple of vectors (#96). The samples are written in an argument and returned: the rule would give the result a tangent of its own,
# not the one of the buffer it shares memory with, and Mooncake has the rules of what they call.
const NOT_MOONCAKE = (init_lrm_vec, inner_samples!, stratified_samples!)
