# The plot that the two figures of this folder share.

using BookCode, CairoMakie

include("model.jl")

"""
    plot_responses(ρ_u; periods = 12) -> Figure

The responses to a cost-push shock of one percent in period 0 whose persistence is `ρ_u`,
under discretion (circles) and commitment (crosses).
"""
function plot_responses(ρ_u; periods = 12)
    p = OptimalPolicyParameters()
    t = 0:periods
    u = ρ_u .^ t        # in percent, and so are the responses
    under_discretion = discretion(u, p; ρ_u)
    under_commitment = commitment(u, p; ρ_u)

    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 460))
    panels = [("Output Gap", :x), ("Inflation", :π), ("Price Level", :p̌)]
    for (i, (title, variable)) in enumerate(panels)
        row, column = fldmod1(i, 2)
        ax = Axis(fig[row, column]; title, xticks = 0:2:periods, ylabel = column == 1 ? "Percent" : "",
                  xlabel = row == 2 ? "Quarters" : "")
        hlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
        scatterlines!(ax, t, under_discretion[variable]; color = :blue, marker = :circle,
                      markersize = 9, markercolor = :white, strokecolor = :blue, strokewidth = 1.2,
                      label = "Discretion")
        scatterlines!(ax, t, under_commitment[variable]; color = :red, marker = :xcross,
                      markersize = 8, label = "Commitment")
        i == 1 && axislegend(ax; position = :rb)
    end
    ax = Axis(fig[2, 2]; title = "Cost-Push Shock", xticks = 0:2:periods, xlabel = "Quarters")
    hlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
    lines!(ax, t, u; color = :black)
    return fig
end
