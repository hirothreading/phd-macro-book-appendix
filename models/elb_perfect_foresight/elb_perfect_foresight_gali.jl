# Optimal policy under discretion and under commitment when the efficient real rate falls to -4
# percent a year for six quarters and the length of the fall is known, following Galí (2015): the output
# gap, inflation, the interest rate and the price level. Used in the chapter on the effective lower bound.

using BookCode, CairoMakie

include("model.jl")

function build_figure(; periods = 16)
    m = PerfectForesightModel()
    r = known_fall()
    under_discretion = discretion_path(m, r; periods)
    under_commitment = commitment_path(m, r)
    t = 0:periods-1

    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 660))
    # Percent for the output gap, percent per year for inflation and the interest rate
    panels = [("Output Gap", :x, 100), ("Inflation", :π, 400), ("Nominal Interest Rate", :i, 400)]
    for (k, (title, variable, scale)) in enumerate(panels)
        row, column = fldmod1(k, 2)
        ax = Axis(fig[row, column]; title, xticks = 0:3:periods, xlabel = row == 2 ? "Quarters" : "",
                  ylabel = k == 1 ? "Percent" : "Percent per year")
        hlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
        scatterlines!(ax, t, scale * under_discretion[variable]; color = :blue, marker = :circle,
                      markersize = 9, markercolor = :white, strokecolor = :blue, strokewidth = 1.2,
                      label = "Discretion")
        scatterlines!(ax, t, scale * under_commitment[variable][1:periods]; color = :red,
                      marker = :xcross, markersize = 8, label = "Commitment")
        k == 1 && axislegend(ax; position = :rb)
    end
    ax = Axis(fig[2, 2]; title = "Efficient Real Rate", xticks = 0:3:periods, xlabel = "Quarters",
              ylabel = "Percent per year")
    hlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
    scatterlines!(ax, t, 400 * under_discretion.r; color = :black, markersize = 6)

    ax = Axis(fig[3, 1:2]; title = "Price Level, Relative to the Quarter before the Shock",
              xticks = 0:3:periods, xlabel = "Quarters", ylabel = "Percent")
    hlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
    scatterlines!(ax, t, 100 * price_level(under_commitment)[1:periods]; color = :red,
                  marker = :xcross, markersize = 8)
    scatterlines!(ax, t, 100 * price_level(under_discretion); color = :blue, marker = :circle,
                  markersize = 9, markercolor = :white, strokecolor = :blue, strokewidth = 1.2)
    return fig
end
