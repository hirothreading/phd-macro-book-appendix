# Impulse responses of consumption, capital and TFP to a one percent technology shock in the
# linearised stochastic growth model, in percent deviations from the steady state. Capital is
# the stock at the start of the period, so it does not move on impact. Used in the chapter on
# solving DSGE models.

using BookCode, CairoMakie

include("model.jl")

function build_figure()
    solution = solve_stochastic_growth(GrowthParameters())
    responses = impulse_responses(solution, TFP_SHOCK * 1.0; periods = 20)     # 1 is one percent
    return irf_grid(["Consumption", "Capital", "TFP"] .=> eachcol(responses))
end
