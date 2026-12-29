# Returns after a doubling of the disaster probability in the business cycle model with disaster
# risk: the risk-free bond, the government bond and equity (left), and the levered claim (right).
# No disaster happens. Used in the chapter on asset prices.

include("model.jl")
include("plots.jl")

function build_figure()
    irf = responses(DisasterParameters(), :probability)
    set_theme!(textbook_theme())
    fig = Figure(; size = (780, 360))
    unlevered = Axis(fig[1, 1]; title = "Bonds and equity", xlabel = "Quarters",
                     ylabel = "Percent a quarter")
    response_lines!(unlevered, irf, [EQUITY, GOVERNMENT_BOND, RISK_FREE])
    levered = Axis(fig[1, 2]; title = "Levered equity", xlabel = "Quarters")
    response_lines!(levered, irf, [LEVERED])
    Legend(fig[2, 1], unlevered; orientation = :horizontal, framevisible = false)
    return fig
end
