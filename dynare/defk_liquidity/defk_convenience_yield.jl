# The convenience yield in the steady state of the model against the ratio of government debt to
# annual output, beside two demand curves for Treasuries that Krishnamurthy and Vissing-Jorgensen
# (2012) estimate: b₁ max{b₂ - debt/GDP, 0}, with b₁ and b₂ from columns 1 (1919-2008) and 2
# (1926-2008, with controls) of their Table 3. Used in the chapter on financial crises.

using BookCode, CairoMakie

include("steady_state.jl")

const DEMAND_CURVES = ["KVJ, 1926–2008" => (b1 = 3.075, b2 = 0.548),
                       "KVJ, 1919–2008" => (b1 = 2.590, b2 = 0.584)]

function build_figure()
    debt_ratios = 0.2:0.001:0.7
    model = [steady_state_prices(ratio; STEADY_STATE_PARAMETERS...).convenience_yield
             for ratio in debt_ratios]
    set_theme!(textbook_theme())
    fig = Figure(; size = (600, 380))
    ax = Axis(fig[1, 1]; xlabel = "Government debt relative to annual output",
              ylabel = "Steady-state convenience yield, annual percent", xticks = 0.2:0.1:0.7)
    vlines!(ax, 0.4; color = :black, linestyle = :dot, linewidth = 1)
    lines!(ax, debt_ratios, model; color = :blue, linewidth = 2, label = "Model")
    for ((label, (; b1, b2)), color, linestyle) in zip(DEMAND_CURVES, (:red, :black), (:dash, :dashdot))
        lines!(ax, debt_ratios, b1 * max.(b2 .- debt_ratios, 0); color, linestyle, label)
    end
    xlims!(ax, 0.2, 0.7)
    ylims!(ax, -0.02, 1.4)
    axislegend(ax; position = :rt, framevisible = false)
    return fig
end
