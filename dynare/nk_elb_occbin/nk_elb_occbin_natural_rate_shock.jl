# The New Keynesian model after a fall in the efficient real rate of 6 percentage points a year,
# with and without the lower bound on the interest rate. Used in the chapter on the effective
# lower bound. Reads the paths that run_nk_elb_occbin.m writes.

using BookCode, CairoMakie, CSV, DataFrames

function build_figure(; quarters = 16)
    paths = first(CSV.read(joinpath(@__DIR__, "results", "large_fall.csv"), DataFrame), quarters)
    t, at_bound = paths.period, paths.period[paths.bound .== 1]

    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 460))
    panel(k, title; ylabel = "Percent per year") = begin
        row, column = fldmod1(k, 2)
        ax = Axis(fig[row, column]; title, ylabel, xticks = 0:3:quarters,
                  xlabel = row == 2 ? "Quarters" : "")
        vspan!(ax, first(at_bound) - 0.5, last(at_bound) + 0.5; color = :gray90)
        hlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
        ax
    end
    with_bound!(ax, y) = scatterlines!(ax, t, y; color = :blue, markersize = 7,
        label = "With the bound")
    without_bound!(ax, y) = scatterlines!(ax, t, y; color = :red, marker = :circle, markersize = 7,
        markercolor = :white, strokecolor = :red, strokewidth = 1.2, label = "Without the bound")

    for (k, title, column, ylabel) in [(1, "Output Gap", "x", "Percent"),
                                       (2, "Inflation", "pi", "Percent per year")]
        ax = panel(k, title; ylabel)
        without_bound!(ax, paths[:, column * "_linear"])
        with_bound!(ax, paths[:, column])
        k == 1 && axislegend(ax; position = :rb)
    end

    ax = panel(3, "Nominal Interest Rate")
    lines!(ax, t, paths.i_n; color = :blue, linestyle = :dot, linewidth = 1.8)
    without_bound!(ax, paths.i_linear)
    with_bound!(ax, paths.i)
    axislegend(ax, [LineElement(; color = :blue, linestyle = :dot, linewidth = 1.8)],
               ["Notional rate, with the bound"]; position = :rb)

    ax = panel(4, "Efficient Real Rate")
    scatterlines!(ax, t, paths.r_e; color = :black, markersize = 7)
    return fig
end
