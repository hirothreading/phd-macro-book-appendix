# The responses of the New Keynesian model with a lower bound on the interest rate to a small and to
# a large fall in the efficient real rate, both divided by the size of the fall. Used in the chapter
# on the effective lower bound. Reads the paths that run_nk_elb_occbin.m writes.

using BookCode, CairoMakie, CSV, DataFrames

function build_figure(; quarters = 16)
    read_paths(file) = first(CSV.read(joinpath(@__DIR__, "results", file), DataFrame), quarters)
    # The size of a fall is the distance of the real rate in period 0 from its steady state.
    steady_state = -400 * log(0.99)
    small, large = read_paths("small_fall.csv"), read_paths("large_fall.csv")

    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 270))
    for (k, (title, column, level)) in enumerate([("Output Gap", :x, 0), ("Inflation", :pi, 0),
                                                  ("Nominal Interest Rate", :i, steady_state)])
        ax = Axis(fig[1, k]; title, xticks = 0:3:quarters, xlabel = "Quarters",
                  ylabel = k == 1 ? "Response per point of the fall" : "")
        hlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
        for (paths, color, markercolor, label) in [(small, :red, :white, "Fall of 2 points"),
                                                   (large, :blue, :blue, "Fall of 6 points")]
            fall = steady_state - paths.r_e[1]
            scatterlines!(ax, paths.period, (paths[:, column] .- level) / fall; color, markercolor,
                          markersize = 7, strokecolor = color, strokewidth = 1.2, label)
        end
        k == 1 && axislegend(ax; position = :rb)
    end
    return fig
end
