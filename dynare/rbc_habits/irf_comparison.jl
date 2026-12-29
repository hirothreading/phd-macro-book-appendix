# The figure that compares the responses to a one percent technology shock in two versions of the
# RBC model with habits and adjustment costs. The two figures of this folder load it with
# `include`.

using BookCode, CairoMakie, CSV, DataFrames

const PANELS = ["Consumption" => :c, "Hours Worked" => :l, "Output" => :y,
                "Investment" => :i, "Capital" => :k, "Technology" => :A]

read_irfs(file) = CSV.read(joinpath(@__DIR__, "results", file), DataFrame)

"""
    compare_irfs(solid, dotted) -> Figure

One panel for each variable, with a solid and a dotted line. `solid` and `dotted` are pairs
`file => label`, where `file` is a CSV file in results/.
"""
function compare_irfs(solid, dotted)
    solid_irfs, dotted_irfs = read_irfs(first(solid)), read_irfs(first(dotted))

    # The solid lines are those of irf_grid. Each panel then gets a dotted line.
    fig = irf_grid([title => solid_irfs[!, name] for (title, name) in PANELS];
                   xlabel = "Quarters")
    axes = filter(content -> content isa Axis, fig.content)
    for (ax, (_, name)) in zip(axes, PANELS)
        lines!(ax, dotted_irfs.period, dotted_irfs[!, name];
               color = :red, linestyle = :dot, linewidth = 2.5)
    end
    Legend(fig[0, :],
           [LineElement(color = :blue),
            LineElement(color = :red, linestyle = :dot, linewidth = 2.5)],
           [last(solid), last(dotted)]; orientation = :horizontal, framevisible = false)
    return fig
end
