# Impulse responses to a permanent TFP shock of one standard deviation in the business cycle model
# with disaster risk: quantities (top) and returns (bottom), without disasters, with a constant
# disaster probability and with a time-varying one. Used in the chapter on asset prices.

include("model.jl")
include("plots.jl")

function build_figure()
    cases = ["No disasters" => DisasterParameters(p̄ = 0, sd_p = 0),
             "Constant probability" => DisasterParameters(sd_p = 0),
             "Time-varying probability" => DisasterParameters()]
    set_theme!(textbook_theme())
    fig = Figure(; size = (780, 520))
    quantity_axes, return_axes = Axis[], Axis[]
    for (column, (title, parameters)) in enumerate(cases)
        irf = responses(parameters, :tfp)
        push!(quantity_axes, Axis(fig[1, column]; title, ylabel = column == 1 ? "Percent" : ""))
        response_lines!(quantity_axes[end], irf, QUANTITIES)
        push!(return_axes, Axis(fig[2, column]; xlabel = "Quarters",
                                ylabel = column == 1 ? "Percent a quarter" : ""))
        response_lines!(return_axes[end], irf, [LEVERED, EQUITY, RISK_FREE])
    end
    linkyaxes!(quantity_axes...)
    linkyaxes!(return_axes...)
    Legend(fig[1, 4], quantity_axes[1]; framevisible = false)
    Legend(fig[2, 4], return_axes[1]; framevisible = false)
    return fig
end
