# Optimal policy under discretion and under commitment for one realisation of the two-state real rate,
# a crisis of ten quarters, the expected length when the low state continues with probability 0.9.
# Nobody knows in advance when the crisis will end. Used in the chapter on the effective lower bound.

using BookCode, CairoMakie

include("commitment.jl")

function build_figure(; crisis = 10, periods = 25)
    m = TwoStateModel()
    under_discretion = realised_path(m, discretion(m), crisis; periods)
    under_commitment = realised_path(commitment_plan(m), crisis; periods)
    t = 0:periods-1

    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 480))
    # Percent for the output gap and the price level, percent per year for the others
    panels = [("Output Gap", path -> 100 * path.x, "Percent"),
              ("Inflation", path -> 400 * path.π, "Percent per year"),
              ("Price Level, Relative to the Quarter before the Shock", path -> 100 * cumsum(path.π), "Percent"),
              ("Nominal Interest Rate", path -> 400 * path.i, "Percent per year")]
    for (k, (title, values, ylabel)) in enumerate(panels)
        row, column = fldmod1(k, 2)
        ax = Axis(fig[row, column]; title, ylabel, xticks = 0:5:periods, xlabel = row == 2 ? "Quarters" : "")
        vspan!(ax, -0.5, crisis - 0.5; color = :gray92)       # the low state
        hlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
        scatterlines!(ax, t, values(under_discretion); color = :blue, marker = :circle, markersize = 8,
                      markercolor = :white, strokecolor = :blue, strokewidth = 1.2, label = "Discretion")
        scatterlines!(ax, t, values(under_commitment); color = :red, marker = :xcross, markersize = 7,
                      label = "Commitment")
        xlims!(ax, -0.5, periods - 0.5)
        k == 1 && axislegend(ax; position = :rb)
    end
    return fig
end
