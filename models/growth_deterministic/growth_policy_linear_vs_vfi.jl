# Consumption as a function of capital in the deterministic growth model: the linearised policy
# function and the solution of the nonlinear model by value function iteration. The dot is the
# steady state, about which the model is linearised. Used in the chapter on solving DSGE models.

using BookCode, CairoMakie

include("model.jl")

function build_figure()
    p = GrowthParameters()
    steady = steady_state(p)
    nonlinear_policy = value_function_iteration(p).policy
    K = range(0.25, 1.75; length = 200) * steady.K

    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; xlabel = L"K_t", ylabel = L"C_t")
    lines!(ax, K, linear_policy(p).(K); color = :blue, label = "Linearised")
    lines!(ax, K, nonlinear_policy.(K); color = :red, linestyle = :dash, label = "Value function iteration")
    scatter!(ax, steady.K, steady.C; color = :black, label = "Steady state")
    axislegend(ax; position = :rb)
    return fig
end
