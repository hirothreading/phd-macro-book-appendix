# Responses of output, hours, inflation and the interest rate to the three "demand" shocks of
# the model of Smets and Wouters (2007): a fall in the risk premium, a rise in exogenous
# spending and an investment-specific technology shock. Posterior means, for shocks of one
# standard deviation, over 20 quarters. Reads the responses that
# run_smets_wouters_2007.m writes.

include("irf_panels.jl")

const DEMAND_SHOCKS = [
    ("eta_b", "Risk premium (a fall)", :blue, :solid),
    ("eta_g", "Exogenous spending", :red, :dash),
    ("eta_i", "Investment", :black, :dot),
]

function build_figure()
    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 450))
    responses = [posterior_irfs(shock) for (shock, _, _, _) in DEMAND_SHOCKS]
    for (k, (variable, _)) in enumerate(PANELS)
        ax = panel_axis(fig, k)
        for ((_, label, color, linestyle), irfs) in zip(DEMAND_SHOCKS, responses)
            lines!(ax, irfs[variable].period, irfs[variable].mean; label, color, linestyle)
        end
    end
    Legend(fig[3, 1:2], content(fig[1, 1]); orientation = :horizontal, framevisible = false)
    return fig
end
